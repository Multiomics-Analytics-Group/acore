import logging
from collections.abc import Iterable

import pandas as pd

from acore.utils import check_columns_in_data, columns_to_drop, numeric_features

logger = logging.getLogger(__name__)


def check_group(data: pd.DataFrame, group: str | None, drop_cols: list) -> None:
    """Raise a ValueError if the group column is missing or also listed in `drop_cols`.

    The group column is returned as the first column of an imputation result, so it
    cannot be dropped as well.

    :param data: DataFrame the group column is looked up in.
    :param group: label of the group column, after it is bound to the data, or None.
    :param drop_cols: column labels to drop, as returned by
                      :func:`acore.utils.columns_to_drop`.
    :raises ValueError: if `group` is not a column of `data`, or is in `drop_cols`.
    """
    if group is None:
        return
    check_columns_in_data(data, group=group)
    if group in drop_cols:
        raise ValueError(
            f"group={group!r} is also listed in drop_cols, but the group column is "
            "returned as the first column of the result. Remove it from drop_cols."
        )


def select_imputation_targets(
    data: pd.DataFrame,
    on_cols: Iterable[str] | None,
    on_rows: Iterable[str] | None,
    drop_cols: Iterable[str] | None,
    group: str | None = None,
) -> tuple[pd.DataFrame, list[str], list[str] | None]:
    """Copy `data`, drop `drop_cols` and resolve which columns and rows to impute.

    :return: tuple of the copied DataFrame (without `drop_cols`), the numeric columns
                     to impute and the row labels found in the index (`None` if `on_rows`
                     is `None`).
    :raises TypeError: if `on_cols` contains non-numeric columns.
    :raises ValueError: if `group` is not a column of `data`, or is listed in
                        `drop_cols`.
    """
    # on_cols is read twice when it overlaps drop_cols, which would exhaust an iterator
    if on_cols is not None:
        on_cols = [on_cols] if isinstance(on_cols, str) else list(on_cols)
    drop_cols = columns_to_drop(data, drop_cols, "drop_cols")
    check_group(data, group, drop_cols)
    if drop_cols:
        if on_cols is not None:
            overlap = set(on_cols) & set(drop_cols)
            if overlap:
                logger.warning(
                    f"Columns in both on_cols and drop_cols will be dropped, not filled: {overlap}"
                )
        df = data.drop(columns=drop_cols)  # already a copy
    else:
        df = data.copy()

    if on_cols is None:
        for col in df.columns[df.dtypes == object]:
            if col == group:
                continue
            try:
                df[col] = pd.to_numeric(df[col])
            except (ValueError, TypeError):
                pass
        features = df.drop(columns=group) if group is not None else df
        cols = numeric_features(features, returned=True, stacklevel=4).columns.tolist()
    else:
        cols = [c for c in on_cols if c in df.columns and c != group]
        non_numeric = [c for c in cols if not pd.api.types.is_numeric_dtype(df[c])]
        if non_numeric:
            raise TypeError(f"Non-numeric columns passed to `on_cols`: {non_numeric}")

    rows = None
    if on_rows is not None:
        on_rows = list(on_rows)
        rows = [r for r in on_rows if r in df.index]
        if len(rows) != len(on_rows):
            logger.warning(
                f"Some rows in `on_rows` were not found in the DataFrame index and will be skipped: "
                f"{set(on_rows) - set(rows)}"
            )
    return df, cols, rows
