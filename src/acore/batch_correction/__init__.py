from __future__ import annotations

import pandas as pd

from acore.utils import (
    columns_to_drop,
    metadata_column,
    numeric_features,
    resolve_metadata,
)

# PyPI pycombat as described in the docstring was never used:
# https://pypi.org/project/pycombat/
# https://github.com/epigenelabs/inmoose is the update from combat.pycombat on PyPI
# from combat.pycombat import pycombat

__all__ = ["combat_batch_correction"]


def combat_batch_correction(
    data: pd.DataFrame,
    batch_col: str | pd.Series,
    *,
    drop_cols: list[str] | None = None,
    keep_batch_col: bool = False,
) -> pd.DataFrame:
    """
    Corrects data for batch effects; the data must have no missing values.

    This function corrects processed data for batch effects. For more information visit:
    https://github.com/epigenelabs/inmoose

    :param data: pandas.DataFrame with samples as rows and protein identifiers as columns.
                 Columns that are not numbers, such as 'sample' and 'group', are kept
                 unchanged in the result, with a warning, unless listed in
                 ``drop_cols``.
                 It must have no missing values (NaN): otherwise the call fails with
                 ``The count matrix contains NaN values``. Run an imputation first, for
                 example ``imputation_KNN``, and pass its result here, not the original
                 table.
    :param batch_col: batch column or Series indexed by samples.
    :param drop_cols: metadata columns to exclude from correction and output.
    :param keep_batch_col: keep the batch labels in the result, as a column named after
                           ``batch_col`` (or the Series name, else 'batch'). Pass
                           ``True`` to colour or group a later step, such as a PCA of
                           the corrected data, by the batch it came from.
    :return: pandas.DataFrame with samples as rows and protein identifiers as columns. The
             ``batch_col`` column is removed from the result unless ``keep_batch_col``
             is ``True``, so by default a later step cannot group by it; the other
             non-numeric columns not in ``drop_cols`` are still there.

    Example::

        result = combat_batch_correction(data, batch_col="batch")

        result = combat_batch_correction(
                    data,
                    batch_col="batch",
                    drop_cols=["subject", "sample", "group"],
                )

        # a table with missing values: impute first, then correct the imputed table
        imputed = imputation_KNN(data, drop_cols=["sample"], group="group")
        result = combat_batch_correction(imputed, batch_col="site")

    """
    batches = resolve_metadata(data, batch_col, "batch_col")
    from inmoose.pycombat import pycombat_norm  # slow import, so only when needed

    excluded = columns_to_drop(data, drop_cols, "drop_cols")
    batch_column = metadata_column(data, batches)
    if batch_column is not None:
        excluded.append(batch_column)
    df = data.drop(columns=excluded)
    df_numeric = numeric_features(df, returned=True)
    num_batches = batches.nunique(dropna=False)
    if df_numeric.empty:
        raise ValueError("No numeric columns found in data.")
    if not num_batches > 1:
        raise ValueError("Only one batch found in data.")
    info_cols = df.columns.difference(df_numeric.columns)
    df_corrected = pd.DataFrame(
        pycombat_norm(df_numeric.T, batches).T,
        index=df.index,
    )
    df_corrected = df_corrected.join(df[info_cols])
    if keep_batch_col:
        df_corrected[batches.name if batches.name is not None else "batch"] = batches

    return df_corrected
