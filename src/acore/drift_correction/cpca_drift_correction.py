"""
Functions for metabolomics drift correction by
Common Principal Components Analysis (CPCA).
"""

import logging
import math

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from acore.utils import columns_to_drop

logger = logging.getLogger(__name__)


def check_missingness(df: pd.DataFrame, rows_to_check: list) -> bool:
    """
    This function checks for NAs in the data frame inside some user-provided rows.

    Parameters
    ---------
    df              : samples as rows, features as columns
    rows_to_check   : list of rows that should be checked for missingness

    Returns
    --------
    Boolean: True if there is missingness, False if there is no missingness.
    """
    na_counts = df.loc[rows_to_check].isna().sum()
    na_features = df.loc[rows_to_check].isna().any(axis=0).sum()

    logger.debug(
        f"Features (cols) with at least one NA: {na_features} / {len(df.columns)}"
    )
    logger.debug("Samples (rows) with at least one NA: %s", na_counts[na_counts > 0])

    return bool(na_counts.any())


def run_cpca_drift_correction(
    df: pd.DataFrame,
    sample_rows: list,
    qc_rows: list,
    n_comps: int = 1,
    *,
    drop_cols: list[str] | None = None,
) -> pd.DataFrame:
    """
    Corrects technical drift using Common Principal Components Analysis (CPCA).
    Adapted from https://github.com/m-baralt/metabolomics_incident_diabetes.

    Parameters
    ----------
    df          : samples as rows, features as columns
    sample_rows : list of sample row indices
    qc_rows     : list of QC row indices
    n_comps     : number of common principal components to remove (default 1)

    drop_cols   : metadata columns to exclude from correction and output

    Returns
    -------
    Input features with corrected values applied to the intensity rows
    (sample_rows + qc_rows). Rows outside those arguments are returned unchanged.
    """
    df = df.drop(columns=columns_to_drop(df, drop_cols, "drop_cols"))
    intensity_rows = sample_rows + qc_rows

    X = df.loc[intensity_rows].values.astype(float)  # shape: (n_samples, n_features)

    if np.isnan(X).any():
        raise ValueError("NA values present in dataset. Consider imputation first.")

    sample_idx = list(range(len(sample_rows)))
    qc_idx = list(range(len(sample_rows), len(intensity_rows)))

    scaler = StandardScaler()
    Xs = scaler.fit_transform(X)  # shape: (n_samples, n_features)

    cov_sample = np.cov(Xs[sample_idx], rowvar=False)
    cov_qc = np.cov(Xs[qc_idx], rowvar=False)
    avg_cov = (cov_sample + cov_qc) / 2

    k = max(n_comps, 3)
    eigenvalues, eigenvectors = np.linalg.eigh(avg_cov)
    eigenvectors = eigenvectors[:, np.argsort(eigenvalues)[::-1]]
    cpcs = eigenvectors[:, :k]

    var_projected = np.sum((Xs @ cpcs) ** 2, axis=0)
    var_cpc = np.round(var_projected / np.sum(Xs**2), 3)[:n_comps]
    logger.info(
        "CPC explained variance: %s",
        str(dict(zip([f"CPC{i + 1}" for i in range(n_comps)], var_cpc))),
    )

    W = cpcs[:, :n_comps]
    Xs_corrected = Xs - Xs @ W @ W.T
    X_corrected = scaler.inverse_transform(
        Xs_corrected
    )  # shape: (n_samples, n_features)

    df_out = df.astype(float)
    df_out.loc[intensity_rows] = X_corrected
    return df_out


def cpca_centroid(
    df: pd.DataFrame,
    # list of row indices, OR dict {group_name: [row indices]}
    sample_rows: list | dict[str, list],
    qc_rows: list,
    log_transform: bool = True,
) -> float:
    """
    Measures how tightly the QC samples cluster after drift correction.

    The QC rows and the sample rows are projected onto the first two principal
    components, and the average Euclidean distance of the QC points to their own
    centroid is returned. Pooled QCs are the same material, so after a good drift
    correction they lie close together: compare the result for corrections with a
    different ``n_comps`` in ``run_cpca_drift_correction`` and prefer the smallest.
    The sample rows only shape the principal components; the distance is computed
    for the QC points alone, also when ``sample_rows`` is a dict of groups.

    Before the PCA, values are coerced to numbers, features (columns) with any
    missing value in the selected rows are dropped, values are optionally
    log-transformed with ``log1p`` after clipping negatives to zero, and each
    feature is standardized. Row labels that are not in the index are skipped.

    Parameters
    ----------
    df            : samples as rows, features as columns, e.g. the output of
                    run_cpca_drift_correction
    sample_rows   : list of sample row indices, or dict {group name: [row indices]}
    qc_rows       : list of QC row indices, at least two
    log_transform : apply log1p to the values before scaling (default True)

    Returns
    -------
    Float: average distance of the QC points to their centroid on the first two
    principal components; smaller means the QCs agree better.
    """
    # Normalise sample_rows to a dict
    if isinstance(sample_rows, list):
        sample_groups = {"Samples": sample_rows}
    else:
        sample_groups = sample_rows

    # Build ordered row + label arrays
    all_rows, labels = [], []
    for group, rows in sample_groups.items():
        for r in rows:
            if r in df.index:
                all_rows.append(r)
                labels.append(group)
    for r in qc_rows:
        if r in df.index:
            all_rows.append(r)
            labels.append("QC")

    # Coerce to numeric, drop features with any NaN
    X = df.loc[all_rows].apply(pd.to_numeric, errors="coerce").dropna(axis=1)

    if log_transform:
        X = np.log1p(X.clip(lower=0))

    X_scaled = StandardScaler().fit_transform(X.values.astype(float))

    pca = PCA(n_components=2)
    coords = pca.fit_transform(X_scaled)

    # define qc points in coords
    for group in list(sample_groups) + ["QC"]:
        mask = [_label == group for _label in labels]
        qc_points = coords[mask]

    # Calculate centroid
    length = qc_points.shape[0]
    sum_x = np.sum(qc_points[:, 0])
    sum_y = np.sum(qc_points[:, 1])
    centroid = sum_x / length, sum_y / length

    distances = [math.dist(point, centroid) for point in qc_points]
    total_distance = sum(distances)
    avg_distance = total_distance / length
    logger.debug(
        f"The average distance of the points to the centroid is {avg_distance:.3f}."
    )

    return avg_distance
