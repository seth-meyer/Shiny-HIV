"""Shared fixtures. Tests that need the built data (data/) skip cleanly when it is absent, e.g. on a fresh clone
before `scripts/build_*.py` has been run.

# R: the equivalent of testthat's helper-*.R files plus skip_if_not(file.exists(...)).
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
FIXTURES = Path(__file__).resolve().parent / "fixtures"

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)


def _have_data() -> bool:
    from stif import config
    return config.ATLAS_PANEL.exists() and config.POPULATION.exists() and config.ADJACENCY.exists()


needs_data = pytest.mark.skipif(not _have_data(), reason="built data/ not found; run scripts/build_*.py first")


@pytest.fixture(scope="session")
def ca_index():
    """The California STI Index with the paper's v2 regions (unweighted, base 2019, suppressed county-years
    excluded and the 2024 STI values from the pooled OLS, as in the R analysis it is checked against), computed once
    per session. (The app's defaults are now multiple imputation, D-44, and forecasts by region, D-45.)"""
    from stif import data, pipeline
    r_regions = data.default_regions()["CA"]["assignment"]   # the R script's regions (Mono in R3), not the paper's (D-71)
    cfg = pipeline.default_index_config("CA", wcb_draws=999, mode="exclude", sti_forecast="ols",
                                        assignment=tuple(sorted(dict(r_regions).items())))
    return pipeline.run_index(cfg)
