# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in
this repository.

## Project

`acore` is a Python package (src layout, `src/acore`) of statistical functions for
multi-omics data: normalization, imputation, differential regulation, enrichment, batch
correction, decomposition, etc. It is the analysis part of an ecosystem with `vuecore`
(visualization) and `vuegen` (reports). Version comes from git tags via `setuptools_scm`.
Python >=3.11.

## Commands

```bash
pip install -e '.[dev]'          # dev install (add '.[all]' for optional network/KM/TDA modules, '.[docs]' for docs)
pytest tests                      # CI runs `python -m pytest tests`
pytest tests/test_normalization.py::test_name   # single test
ruff check src                    # lint incl. import sorting (CI); add --fix to sort imports
ruff format .                     # format (CI checks `ruff format --check .`)
pytest tests_api                  # tests hitting external APIs (UniProt etc.); run separately, weekly CI only
```

Pre-commit (`.pre-commit-config.yaml`) runs `ruff check` (incl. isort rules) on `src/`
and `ruff format`, mirroring CI; set up once per clone with `pip install pre-commit &&
pre-commit install`, run manually with `pre-commit run --all-files`. Don't bypass it with
`--no-verify`.

Docs: `pip install .[docs]`, then `sphinx-build` from `docs/` (see `docs/README.md`).
Notebooks in `docs/api/` are paired with `.py` (jupytext percent format, configured in
`docs/api/jupytext.toml`) — edit/commit both. Notebooks that depend on external APIs are
excluded from docs execution (`nb_execution_excludepatterns` in `docs/conf.py`) and
tested by `.github/workflows/api_notebooks.yml`.

## Architecture

- Each analysis area is a subpackage of `src/acore/` (e.g. `normalization`,
  `imputation_analysis`, `differential_regulation`, `enrichment_analysis`,
  `multiple_testing`, `batch_correction`, `decomposition`, `exploratory_analysis`). Only
  the core ones are imported in `acore/__init__.py`; modules needing optional
  dependencies (`network_analysis`, `kaplan_meier_analysis`, `tda_analysis`,
  `publications_analysis`, ...) are not, and rely on the `all` extra.
- `acore/types/` holds `pandera` `DataFrameModel` schemas for the result DataFrames of
  analyses (e.g. `EnrichmentAnalysisSchema` in `types/enrichment_analysis.py`). When
  adding or changing result columns in an analysis (e.g. odds ratio columns in
  enrichment), update the matching schema too.
- `enrichment_analysis/`: `annotate.py` and `permutations_enrichment.py` plus
  `statistical_tests/` (`fisher.py` for over-representation, `kolmogorov_smirnov.py` for
  ranked enrichment). The current branch work is on over-representation odds ratios
  (`odds_ratio`, `odds_ratio_lower`; lower bound is for ranking/plotting only).
- Dependency pins carry ToDo notes in `pyproject.toml` (`pandas<3`, `pingouin<0.6`,
  `scipy>=1.11`: Fisher odds-ratio confidence interval, `false_discovery_control` in
  DESeq2); check them before bumping.
- `differential_regulation/deseq2.py` is a numpy/scipy port of pyDESeq2's Wald test
  (`~group` designs only); `run_deseq2` in `differential_regulation/__init__.py` is its
  public entry point, `estimate_size_factors`, `normalize_counts` and
  `variance_stabilizing_transformation` in `deseq2.py` serve count QC.
  `tests/test_deseq2_wald.py` checks it against `pydeseq2` (a `dev` dependency only) on
  `example_data/PRJNA1158806/` (E. coli RNA-seq counts).
- `skills/acore/` contains an agent skill (SKILL.md + references) describing the acore
  API; keep it consistent when public API changes. `docs/skills.md` documents it.
- `docs/` is Sphinx (myst-nb); `docs/reference` is API reference, `docs/api` and
  `docs/analyses` hold executable example notebooks, `docs/sections_readme` and
  `split_readme.py` derive docs pages from the README.

## Design guidelines for analysis functions

Public analysis functions (`run_ttest`, `run_anova`, `run_deseq2`, ...) share one shape;
follow it when adding one:

- Input: a wide DataFrame with samples as rows and features as columns, plus metadata
  columns named by arguments (`group="group"`, `subject=...`) and `drop_cols` for other
  non-feature columns. Two-group comparisons take `condition1`, `condition2` (both or
  neither; neither infers them from exactly two groups in sort order, otherwise a
  `ValueError` listing the groups). `condition2` is the reference: `log2FC` is
  `condition1` over `condition2`.
- Validate arguments up front with `acore.utils.check_columns_in_data` (missing columns
  raise a `ValueError` naming the argument) and resolve `drop_cols` with
  `acore.utils.columns_to_drop` (missing ones only warn). Check input assumptions (e.g.
  raw integer counts for DESeq2) and say in the error how to fix the input.
- Output: one row per feature, long format, with the shared column names `identifier`,
  `group1`, `group2`, `log2FC`, `FC`, `pvalue`, `padj`, `rejected`, `-log10 pvalue`,
  `correction`, `Method`; method-specific columns are added to these, not renamed.
- Every result has a `pandera` schema in `acore/types/` (e.g. `TtestSchema`,
  `Deseq2Schema` in `types/differential_analysis.py`); annotate the return as
  `DataFrame[Schema]` and end with `return Schema.validate(result)`.
- List the function in the module's `__all__`, write a numpy-style docstring
  (`Parameters`, `Raises` with `ValueError`, `Returns` listing the columns, an
  `Examples` section), and update `skills/acore/` when the public API changes. Prefer
  numpy docstrings for new code; existing reST docstrings need not be converted
  unless the function is otherwise being rewritten.
- Ported algorithms are tested against their reference implementation (`snfpy`,
  `pydeseq2`), which goes in the `dev` extra and is imported in the test with
  `pytest.importorskip`. Example data used by tests and docs lives in the top-level
  `example_data/<dataset>/` (with a README; `docs/api/example_data` and
  `docs/analyses/example_data` are symlinks to it). `docs/example_data/` holds the
  notebooks that download and prepare it.

## Docs hints

- use for imports module level assignments. So rather write `import acore.normalization`
  than `from acore.normalization import normalize_data` to use `normalize_data` in the
  notebook.
- the preferrred width for plotly figures is 790px as it fits nicely in the docs layout.
  Use `fig.update_layout(width=790)` or `width=790` in `px.scatter` etc. to set it.

## Conventions

- Commit messages in this repo use gitmoji prefixes (e.g. `:art: format`, `:wrench:`,
  `🚧`).
- PRs target `main`; a PR template is in `.github/PULL_REQUEST_TEMPLATE.md`.
