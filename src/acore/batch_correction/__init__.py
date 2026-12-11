from __future__ import annotations

import pandas as pd

from acore.utils import columns_to_drop, metadata_column, resolve_metadata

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
) -> pd.DataFrame:
    """
    This function corrects processed data for batch effects. For more information visit:
    https://github.com/epigenelabs/inmoose

    :param data: pandas.DataFrame with samples as rows and protein identifiers as columns.
    :param batch_col: batch column or Series indexed by samples.
    :param drop_cols: metadata columns to exclude from correction and output.
    :return: pandas.DataFrame with samples as rows and protein identifiers as columns.

    Example::

        result = combat_batch_correction(
                    data,
                    batch_col="batch",
                    drop_cols=["subject", "sample", "group"],
                )

    """
    batches = resolve_metadata(data, batch_col, "batch_col")
    from inmoose.pycombat import pycombat_norm  # slow import, so only when needed

    excluded = columns_to_drop(data, drop_cols, "drop_cols")
    batch_column = metadata_column(data, batches)
    if batch_column is not None:
        excluded.append(batch_column)
    df = data.drop(columns=excluded)
    df_numeric = df.select_dtypes("number")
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

    return df_corrected
