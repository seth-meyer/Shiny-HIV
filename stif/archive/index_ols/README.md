# Index OLS (archived)

**The usefulness of Index OLS was not realized, as it needed additional refinement in methodology design to be useful. It has been replaced by Index LASSO.**

Index OLS (decisions D-50 and D-52) regressed a region's HIV index on regional STI indexes, one observation per year,
by OLS: the region's own gonorrhea, chlamydia and syphilis indexes, ad hoc cross-region tests, and supplemental AR(1)
equations. It was a sub-tab of the STI Index tab and a report of its own from v1.5.0 to v1.7.6. It was retired on
2026-12-18 (D-85).

## What still runs

| File | What it is |
|---|---|
| `model.py` | the estimation, tables and notes (was `stif/index_ols.py`) |
| `figures.py` | the figure for the app and for the PDF |
| `report.py` | the report section and the stand-alone PDF (`index_ols_pdf(run, OLSConfig())`) |
| `methods.py` | Methods M9 with every formula |

`tests/test_index_ols.py` keeps these working. `stif/records.py` can still write the Index OLS record block, so an
archived run's configuration hash can be checked; every hash cited before stays valid.

## What is kept as text (`removed/`)

The sub-tab (`index_tab.py.txt`), the pipeline functions, the command-line script, section 4c of the Python and R
reproduction scripts, and the full test file.

## The last release with Index OLS in the app

Tag `shiny-hiv-1.7.6` (Zenodo 10.5281/zenodo.25363687). Bundles of reproduction code made with it still run: they do
not import this app.

```python
from stif import pipeline
from stif.archive.index_ols import model
run = pipeline.run_index(pipeline.default_index_config("CA"))
ols = model.compute(run["res"], model.OLSConfig())
model.table_num(ols, "own", "hiv_prevalence").display()
```
