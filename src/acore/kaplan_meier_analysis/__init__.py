from typing import Any

import pandas as pd

try:
    from lifelines import KaplanMeierFitter, NelsonAalenFitter
    from lifelines.statistics import multivariate_logrank_test
except ImportError as e:
    raise ImportError(
        "Error importing lifelines module. Make sure lifelines is installed. "
        "Install it with: pip install 'acore[all]'"
        f"\n\nError: {e}"
    ) from e


from acore.utils import bind_metadata, check_columns_in_data, columns_to_drop


def get_data_ready_for_km(
    dfs_dict: dict[str, pd.DataFrame], args: dict[str, Any]
) -> pd.DataFrame | None:
    kmdf = None
    for df_key, df in dfs_dict.items():
        if df_key == "clinical":
            kmdf = df
        else:
            if "marker" in args and "index_col" in args:
                how = "half"
                value = None
                if "how" in args:
                    how = args["how"]
                if "value" in args:
                    value = args["value"]
                mdf = group_data_based_on_marker(
                    df, args["marker"], args["index_col"], how, value
                )

    if kmdf is not None and "index_col" in args and args["index_col"] in kmdf:
        index_col = args["index_col"]
        kmdf = kmdf.set_index(index_col).join(mdf.set_index(index_col), how="inner")

    return kmdf


def group_data_based_on_marker(
    df: pd.DataFrame,
    marker: str | None,
    index_col: str | None,
    how: str,
    value: float | None,
) -> pd.DataFrame:
    mdf = pd.DataFrame()
    if (
        index_col is not None
        and marker is not None
        and index_col in df
        and marker in df
    ):
        mdf = df[[marker, index_col]]
        if how == "cutoff":
            mdf["new_grouping"] = mdf.apply(
                lambda row: (
                    str(marker) + "+" if row[marker] >= value else str(marker) + "-"
                )
            )
        elif how == "top" or how == "top%":
            mdf = mdf.sort_values(by=marker, ascending=False)
            num_values = len(mdf[marker].values.tolist())
            if how == "top%":
                value = int(num_values * value / 100)
            if value < num_values:
                labels = [str(marker) + "+"] * value
                labels.extend([str(marker) + "-"] * (num_values - value))
            else:
                print(
                    f"Invalid value provided. Exceeded maximum number of samples {num_values}"
                )
            mdf["new_grouping"] = labels
        else:
            print(f"Grouping method {how} not implemented. Try with 'cutoff' or 'top'")

    return mdf


def run_km(
    data: pd.DataFrame | dict[str, pd.DataFrame],
    time_col: str | pd.Series,
    event_col: str | pd.Series,
    group_col: str | pd.Series,
    args: dict[str, Any] | None = None,
    *,
    drop_cols: list[str] | None = None,
) -> tuple[list[KaplanMeierFitter] | pd.DataFrame, str | None]:
    """Fit survival curves using columns or sample-indexed Series.

    :param drop_cols: metadata columns to exclude from the survival input.
    """
    if args is None:
        args = {}
    kmdf = None
    kmf = pd.DataFrame()
    summary = None
    if isinstance(data, dict):
        kmdf = get_data_ready_for_km(data, args)
        group_col = "new_grouping"
    elif isinstance(data, pd.DataFrame):
        kmdf = data

    if kmdf is not None:
        excluded = columns_to_drop(kmdf, drop_cols, "drop_cols")
        kmdf, columns = bind_metadata(
            kmdf, group_col=group_col, time_col=time_col, event_col=event_col
        )
        check_columns_in_data(kmdf, **columns)
        kmdf = kmdf.drop(
            columns=[col for col in excluded if col not in columns.values()]
        )
        kmf, summary = get_km_results(kmdf, **columns)

    return kmf, summary


def get_km_results(
    df: pd.DataFrame, group_col: str, time_col: str, event_col: str
) -> tuple[list[KaplanMeierFitter], str | None]:
    models = []
    summary_ = None
    summary_result = None
    df = df[[event_col, time_col, group_col]].dropna()
    df[event_col] = df[event_col].astype("category")
    df[event_col] = df[event_col].cat.codes
    df[time_col] = df[time_col].astype("float")
    if not df.empty:
        for name, grouped_df in df.groupby(group_col):
            kmf = KaplanMeierFitter()
            t = grouped_df[time_col]
            e = grouped_df[event_col]
            kmf.fit(t, event_observed=e, label=f"{name} (N={len(t)})")
            models.append(kmf)

        summary_ = multivariate_logrank_test(
            df[time_col].tolist(),
            df[group_col].tolist(),
            df[event_col].tolist(),
            alpha=99,
        )

    if summary_ is not None:
        summary_result = (
            f"Multivariate logrank test: pval={summary_.p_value}, "
            f"t_statistic={summary_._test_statistic}"
        )

    return models, summary_result


def get_hazard_ratio_results(
    df: pd.DataFrame, group_col: str, time_col: str, event_col: str
) -> list[NelsonAalenFitter]:
    models = []
    df = df[[event_col, time_col, group_col]].dropna()
    df[event_col] = df[event_col].astype("category")
    df[event_col] = df[event_col].cat.codes
    df[time_col] = df[time_col].astype("float")
    if not df.empty:
        for name, grouped_df in df.groupby(group_col):
            hr = NelsonAalenFitter()
            t = grouped_df[time_col]
            e = grouped_df[event_col]
            hr.fit(
                t, event_observed=e, label=name + " (N=" + str(len(t.tolist())) + ")"
            )
            models.append(hr)

    return models
