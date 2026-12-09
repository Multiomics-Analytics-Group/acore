from typing import Any

import pandera.pandas as pa
import pydantic
from pandera.pandas import DataFrameModel, Field, SeriesSchema

# from pandera.typing.pandas import DataFrame, Series


class SampleQCSchema(DataFrameModel):
    """Schema for :func:`acore.exploratory_analysis.qc.sample_qc` results."""

    group: Any = Field(nullable=True)
    missing_pct: float = Field(ge=0, le=100, nullable=True)
    median_peer_r: float = Field(nullable=True)
    peers_compared: int = Field(ge=0)


class FeatureQCSchema(DataFrameModel):
    """Schema for :func:`acore.exploratory_analysis.qc.feature_qc` results.

    Holds one ``missing_pct_<group>`` column per study group.
    """

    missing_pct_group: float = Field(
        alias=r"missing_pct_.+", regex=True, ge=0, le=100, nullable=True
    )
    worst_group_missing_pct: float = Field(ge=0, le=100, nullable=True)
    coverage_flag: bool
    qc_missing_pct: float = Field(ge=0, le=100, nullable=True)
    qc_cv_pct: float = Field(ge=0, nullable=True)
    blanks_observed: int = Field(ge=0)
    blank_to_study: float = Field(nullable=True)
    blank_flag: bool


class TwoComponentSchema(DataFrameModel):
    """
    Schema for the PCA components DataFrame.
    """

    group: str | None = Field(nullable=False)
    x: float = Field(coerce=True)
    y: float = Field(coerce=True)


class TwoLoadingsSchema(TwoComponentSchema):
    """
    Schema for the PCA loadings DataFrame.
    """

    value: float | None = Field(
        nullable=False,
        description="Variance of feature explained by the extracted components.",
    )


class ThreeComponentSchema(TwoComponentSchema):
    """
    Schema for the components DataFrame if three (or more) components are requested.
    Further components are named "3", "4", ... and are not validated.
    """

    z: float = Field(coerce=True)

    class Config:
        strict = False  # allow additional components and annotation columns


class ThreeLoadingsSchema(ThreeComponentSchema):
    """
    Schema for the PCA loadings DataFrame if three (or more) components are requested.
    """

    value: float | None = Field(
        nullable=False,
        description="Variance of feature explained by the extracted components.",
    )


TwoVariance = SeriesSchema(float, checks=pa.Check(lambda x: x >= 0, element_wise=True))

# explained variance ratios are fractions of the total variance
VarianceRatio = SeriesSchema(
    float, checks=pa.Check(lambda x: 0 <= x <= 1, element_wise=True)
)

AnnotationSchema = SeriesSchema(str)


class AnnotationResult(pydantic.BaseModel):
    """
    Represents the annotation result from exploratory analysis.

    The fields ``x``, ``y``, ``z`` and ``value`` map the column names of the results
    to readable names, i.e. they can be used with
    ``df.rename(columns=annotation.model_dump(exclude_none=True))`` and as axis labels.
    """

    x: str
    y: str
    z: str | None = pydantic.Field(default=None)
    value: str | None = pydantic.Field(default=None)
    group: str | None = pydantic.Field(default=None)
