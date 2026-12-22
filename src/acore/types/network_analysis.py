"""Result types of Similarity Network Fusion (SNF) in
:func:`acore.network_analysis.run_snf`."""

from typing import NamedTuple

import numpy as np
import pandas as pd
import pandera.pandas as pa
from pandera.pandas import DataFrameModel, Field
from pandera.typing.pandas import DataFrame


class SNFFeatureScoresSchema(DataFrameModel):
    """
    Feature ranking of SNF: one row per feature, indexed by feature name, sorted by
    ``MIscore`` (highest first).
    """

    MIscore: float = Field(
        ge=0,
        le=1,
        description="Normalized mutual information between the SNF clusters and the "
        "clusters obtained from this feature alone.",
    )
    dataset: str = Field(description="Dataset (key of the input dict) of the feature.")

    class Config:
        strict = True


class SNFClustersSchema(DataFrameModel):
    """SNF cluster of each sample, indexed by sample identifier."""

    cluster: int = Field(ge=1, description="Cluster label, starting at 1.")

    class Config:
        strict = True


class SNFFusedNetworkSchema(DataFrameModel):
    """
    Fused samples x samples affinity (similarity) network of SNF. Index and columns are
    the sample identifiers in the same order; the matrix is symmetric with
    nonnegative, finite values.
    """

    class Config:
        dtype = float

    @pa.dataframe_check
    def square_with_matching_labels(cls, df: pd.DataFrame) -> bool:
        return df.shape[0] == df.shape[1] and df.index.equals(df.columns)

    @pa.dataframe_check
    def symmetric_nonnegative_finite(cls, df: pd.DataFrame) -> bool:
        values = df.to_numpy()
        return bool(
            np.isfinite(values).all()
            and (values >= 0).all()
            and np.allclose(values, values.T)
        )


class SNFResult(NamedTuple):
    """
    Result of :func:`acore.network_analysis.run_snf`. A tuple, so it can be unpacked
    as ``feature_scores, fused_network, clusters, silhouette = run_snf(...)``.
    """

    feature_scores: DataFrame[SNFFeatureScoresSchema]
    """Feature ranking by normalized mutual information with the SNF clusters."""
    fused_network: DataFrame[SNFFusedNetworkSchema]
    """Fused samples x samples affinity network."""
    clusters: DataFrame[SNFClustersSchema]
    """SNF cluster of each sample."""
    silhouette: float
    """Silhouette score of the clusters, computed from the fused affinities."""
