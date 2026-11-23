"""The Population Dashboard's Moran's I (D-47) and the hang watchdog (stif/watchdog.py, D-48).

# R: testthat::test_that(...) blocks.
"""
from __future__ import annotations

import asyncio
import threading
import time

import numpy as np
import pytest

from conftest import needs_data


# ---------------------------------------------------------------------------------------------------------------------
# Watchdog
# ---------------------------------------------------------------------------------------------------------------------
def test_beat_outside_a_job_is_a_no_op():
    from stif import watchdog
    watchdog.beat("nothing to record")                       # must not raise


def test_a_job_without_beats_is_stalled_and_a_beat_clears_it(capsys):
    from stif import watchdog
    done = threading.Event()
    go_on = threading.Event()

    def worker():
        with watchdog.job("test job", "S1"):
            watchdog.beat("step one")
            go_on.wait(5)                                    # "hung" here
            watchdog.beat("step two")
        done.set()

    t = threading.Thread(target=worker)
    t.start()
    time.sleep(0.3)
    st = watchdog.stalled("S1", seconds=0.2)
    assert [j.step for j in st] == ["step one"]
    assert watchdog.stalled("another session", seconds=0.2) == []
    j = st[0]
    j.reported = True
    summary = watchdog.report_hang(j)
    err = capsys.readouterr().err
    assert watchdog.MESSAGE in err and "test job" in err and "go_on.wait" in err      # the stuck line is in the stack
    assert "step one" in summary
    assert watchdog.current_step("S1", "test") == "step one"
    go_on.set()
    done.wait(5)
    t.join()
    assert watchdog.stalled("S1", seconds=0.2) == []
    assert j in watchdog.recovered("S1", seconds=0.2) and j.status == "done"


def test_an_exception_in_a_job_prints_its_traceback(capsys):
    from stif import watchdog

    def boom():
        raise ValueError("broken on purpose")

    with pytest.raises(ValueError):
        asyncio.run(watchdog.run_in_job("failing job", "S2", boom))
    err = capsys.readouterr().err
    assert "failing job" in err and "Traceback" in err and "broken on purpose" in err
    try:
        boom()
    except ValueError:
        msg = watchdog.log_exception("The thing")
    assert msg.startswith(watchdog.MESSAGE) and "broken on purpose" in msg


def test_run_in_job_returns_the_value_and_beats_reach_the_job():
    from stif import watchdog
    seen = {}

    def work(x):
        watchdog.beat("inside")
        seen["step"] = watchdog.current_step("S3")
        return x * 2

    assert asyncio.run(watchdog.run_in_job("doubling", "S3", work, 21)) == 42
    assert seen["step"] == "inside"


def test_hang_seconds_is_thirty_and_the_message_is_seths():
    from stif import watchdog
    from stif.config import HANG_SECONDS
    assert HANG_SECONDS == 30
    assert watchdog.MESSAGE == "Error: Check terminal for any error codes"
    assert "30000" in watchdog.CLIENT_JS and watchdog.MESSAGE in watchdog.CLIENT_JS


# ---------------------------------------------------------------------------------------------------------------------
# Moran's I by region
# ---------------------------------------------------------------------------------------------------------------------
def test_morans_i_is_unchanged_by_rescaling():
    """Within a region the index is the rate over a constant, so the index and the rate have the same Moran's I."""
    from stif import spatial
    rng = np.random.default_rng(1)
    n = 12
    W = (rng.random((n, n)) < 0.3).astype(float)
    np.fill_diagonal(W, 0)
    W = np.maximum(W, W.T)
    z = rng.lognormal(size=n)
    a = spatial.morans_i(z, W, 99, seed=3)
    b = spatial.morans_i(z / 7.3, W, 99, seed=3)
    assert a["I"] == pytest.approx(b["I"], rel=1e-12) and a["p_sim"] == b["p_sim"]


@needs_data
def test_region_groups_use_only_pairs_inside_the_region():
    from stif import moran as mo, pipeline, spatial
    cfg = pipeline.default_index_config("CA", mode="exclude")
    run = {"cfg": cfg}
    groups = mo.groups_from_run(run)
    assert [g for g, _ in groups] == list(cfg.regions)
    t = mo.by_year("CA", groups, "chlamydia")
    assert set(t["group"]) <= set(cfg.regions) and (t["n"] >= mo.MIN_COUNTIES).all()
    # one group-year recomputed by hand: W restricted to the region's counties
    g, fips = groups[1]
    row = t[(t["group"] == g) & (t["year"] == 2019)].iloc[0]
    v = mo.values("CA", "chlamydia")
    q = v[(v["year"] == 2019) & v["fips"].isin(fips)].drop_duplicates("fips")
    W = spatial.weight_matrix(list(q["fips"]), spatial.edges(tuple(sorted(fips)), "queen", 5, 100.0, False))
    assert set(np.argwhere(W > 0).ravel()) <= set(range(len(q)))
    r = spatial.morans_i(q["value"].to_numpy(float), W, mo.PERMUTATIONS, seed=2019)
    assert row["I"] == pytest.approx(r["I"], rel=1e-12) and row["p_sim"] == r["p_sim"]
    # the whole state is one group
    s = mo.by_year("CA", mo.state_group("CA"), "chlamydia")
    assert set(s["group"]) == {"State"}


@needs_data
def test_lisa_within_regions_labels_every_county_with_a_value():
    from stif import moran as mo, pipeline
    cfg = pipeline.default_index_config("CA", mode="exclude")
    groups = mo.groups_from_run({"cfg": cfg})
    li = mo.lisa("CA", groups, "hiv_prevalence", 2023)
    assert set(li["cluster"]) <= {"HH", "LL", "HL", "LH", "n.s.", "no neighbours"}
    assigned = dict(cfg.assignment)
    assert all(assigned[f] == g for f, g in zip(li["fips"], li["group"]))
    assert mo.values("CA", "population", "atlas_total")["value"].notna().all()
