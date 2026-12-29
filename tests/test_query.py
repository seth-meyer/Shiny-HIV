"""Questions about the published numbers (stif/query.py and planner._lookup, D-89). The queries are checked against the
same figures worked out in pandas from the app's own panel. No test needs Ollama.

# R: testthat::expect_equal(dbGetQuery(con, sql)$rate, panel |> filter(...) |> pull(rate))
"""
from __future__ import annotations

import json
import sys

import numpy as np
import pandas as pd
import pytest

from conftest import FIXTURES, ROOT, needs_data
from stif import data, planner, query
from stif.query import Limit, Query

sys.path.insert(0, str(ROOT / "scripts"))
import eval_planner                                      # noqa: E402

pytestmark = needs_data
SETS = json.loads((FIXTURES / "planner_questions.json").read_text(encoding="utf-8"))
LOOKUPS = [*SETS["lookup_practice"], *SETS["lookup_test"]]
WI = Query("hiv_diagnoses", (2018,), states=("WI",))


def ask(question: str, **reply) -> planner.Answer:
    return planner.build(question, {"action": "lookup", "states": [], **reply})


def toy(monkeypatch, rows):
    """Run statements on a small table in place of the data: (fips, state, year, cases or None if withheld, people)."""
    d = pd.DataFrame(rows, columns=["fips", "state", "year", "cases", "population"])
    held = d["cases"].isna()
    d = d.assign(county=d["fips"], measure="hiv_diagnoses", rate=1e5 * d["cases"] / d["population"],
                 status=np.where(held, "suppressed", np.where(d["cases"] == 0, "zero", "positive")),
                 cases_lo=d["cases"].fillna(1), cases_hi=d["cases"].fillna(4))

    def execute(statement):
        import duckdb
        con = duckdb.connect()
        con.register("county_year", d)
        return con.execute(statement).df()
    monkeypatch.setattr(query, "execute", execute)


# ---- the numbers ---------------------------------------------------------------------------------------------------------
def test_the_view_is_the_app_s_panel():
    """Same rows, rates, counts and denominators as data.panel(), except the blank denominators of view_sql()."""
    v = query.execute("SELECT fips, measure, year, status, cases, rate, population FROM county_year")
    p = data.panel().rename(columns={"disease": "measure", "obs_status": "status"})
    m = v.merge(p, on=["fips", "measure", "year"], suffixes=("", "_app"), validate="one_to_one")
    assert len(m) == len(v) == len(p) and (m["status"] == m["status_app"].astype(str)).all()
    for c in ("cases", "rate"):
        np.testing.assert_array_equal(m[c], m[f"{c}_app"])
    blank = m["population"].isna() & m["population_app"].notna()
    np.testing.assert_array_equal(m.loc[~blank, "population"], m.loc[~blank, "population_app"])
    assert set(m.loc[blank, "state"]) == {"CT", "SD"} and set(m.loc[blank, "measure"]) == {"hiv_diagnoses", "hiv_prevalence"}


def test_the_ranking_seth_asked_for():
    """Highest HIV diagnosis rates in Wisconsin in 2018, against pandas."""
    a = ask("What are the highest HIV diagnosis rate counties in Wisconsin in 2018?")
    assert a.ready and a.queries == [WI]
    res = query.run(WI)
    d = data.state_frame("WI")
    d = d[(d["disease"] == "hiv_diagnoses") & (d["year"] == 2018)].set_index("fips")
    want = d["rate"].dropna()
    got = res.table.set_index("id")
    pd.testing.assert_series_equal(got.loc[want.index, "lo"], want, check_names=False)
    pd.testing.assert_series_equal(got.loc[want.index, "rank"].astype(float), want.rank(ascending=False, method="min"),
                                   check_names=False)
    assert list(query.view(res)["county"]) == ["Milwaukee County", "Dane County", "Kenosha County", "Brown County",
                                               "Racine County", "Outagamie County"]
    # possible ranks, from the suppressed counties' 1 to 4 cases over the population aged 13+
    held = d[d["obs_status"] == "suppressed"]
    lo, hi = 1e5 / held["pop13"], 4e5 / held["pop13"]
    for f in want.index[want > 0]:
        above = (want > want[f]).sum()
        assert got.loc[f, "rank_best"] == 1 + above + (lo > want[f]).sum()
        assert got.loc[f, "rank_worst"] == 1 + above + (hi > want[f]).sum()
    text = query.text(res)
    assert "21 of 72 counties" in text and "45 counties have a published figure of zero" in text


@pytest.mark.parametrize("order", ["highest", "lowest"])
@pytest.mark.parametrize("value", ["rate", "cases"])
def test_possible_ranks_are_the_extremes_over_every_withheld_count(monkeypatch, order, value):
    """Fill in the withheld counts in all 4^3 ways: each place's rank runs exactly from rank_best to rank_worst."""
    import itertools
    rows = [("1", "WI", 2018, 9, 90_000), ("2", "WI", 2018, 5, 30_000), ("3", "WI", 2018, None, 8_000),
            ("4", "WI", 2018, None, 25_000), ("5", "WI", 2018, 0, 5_000), ("6", "WI", 2018, None, 60_000)]
    toy(monkeypatch, rows)
    t = query.run(Query("hiv_diagnoses", (2018,), states=("WI",), order=order, value=value)).table.set_index("id")
    ranks = []
    for fill in itertools.product([1, 2, 3, 4], repeat=3):
        it = iter(fill)
        s = pd.Series({f: (next(it) if c is None else c) / (n if value == "rate" else 1) for f, _, _, c, n in rows})
        ranks.append(s.rank(ascending=order == "lowest", method="min"))
    r = pd.concat(ranks, axis=1)
    assert (t["rank_best"].reindex(r.index) <= r.min(axis=1)).all() and (t["rank_worst"].reindex(r.index) >= r.max(axis=1)).all()
    published = ["1", "2", "5"]                            # exact for these; a tie among withheld counts can narrow others
    assert (t["rank_best"][published] == r.min(axis=1)[published]).all()
    assert (t["rank_worst"][published] == r.max(axis=1)[published]).all()


def test_several_years_make_one_rate_and_need_every_year(monkeypatch):
    toy(monkeypatch, [("1", "WI", 2018, 10, 50_000), ("1", "WI", 2019, 30, 150_000), ("2", "WI", 2018, 8, 40_000),
                      ("2", "WI", 2019, None, 40_000)])
    t = query.run(Query("hiv_diagnoses", (2018, 2019), states=("WI",))).table.set_index("id")
    assert t.loc["1", "lo"] == t.loc["1", "hi"] == pytest.approx(20)                   # not the mean of 20 and 20 by luck:
    assert (t.loc["2", "lo"], t.loc["2", "hi"]) == (pytest.approx(11.25), pytest.approx(15))         # (8+1)/80k, (8+4)/80k
    s = query.run(Query("hiv_diagnoses", (2018, 2019), level="state")).table.iloc[0]
    assert (s["c_lo"], s["c_hi"], s["r_lo"]) == (49, 52, pytest.approx(1e5 * 49 / 280_000))


def test_change_has_the_sign_and_the_range_of_last_minus_first(monkeypatch):
    toy(monkeypatch, [("1", "WI", 2010, 10, 100_000), ("1", "WI", 2020, 5, 100_000), ("2", "WI", 2010, None, 100_000),
                      ("2", "WI", 2020, 6, 100_000), ("3", "WI", 2010, 0, 100_000), ("3", "WI", 2020, 7, 100_000)])
    q = Query("hiv_diagnoses", (2010, 2020), kind="change", states=("WI",))
    t = query.run(q).table.set_index("id")
    assert (t.loc["1", "lo"], t.loc["1", "hi"]) == (-5, -5) and (t.loc["2", "lo"], t.loc["2", "hi"]) == (2, 5)
    from dataclasses import replace
    t = query.run(replace(q, percent=True)).table.set_index("id")
    assert t.loc["1", "lo"] == -50 and (t.loc["2", "lo"], t.loc["2", "hi"]) == (50, 500)
    assert np.isnan(t.loc["3", "lo"])                                                  # no percent change from zero
    down = query.view(query.run(replace(q, order="lowest")))
    assert list(down["id"]) == ["1", "3"]                                              # the largest decrease first


def test_state_totals_match_the_panel():
    t = query.run(Query("chlamydia", (2022,), level="state")).table.set_index("id")
    p = data.panel()
    p = p[(p["disease"] == "chlamydia") & (p["year"] == 2022) & p["cases"].notna()].groupby("state")[["cases", "pop_total"]].sum()
    np.testing.assert_allclose(t.loc[p.index, "c_lo"], p["cases"])
    np.testing.assert_allclose(t.loc[p.index, "r_lo"], 1e5 * p["cases"] / p["pop_total"])
    assert np.isnan(t.loc["CT", "lo"])                     # the whole state is suppressed in 2022 (D-04): no bounds


def test_no_rate_is_made_up_where_cdc_publishes_only_counts():
    county = query.run(Query("hiv_diagnoses", (2015,), states=("CT",))).table
    assert county["r_lo"].isna().all() and county["c_lo"].notna().sum() == 9
    assert query.run(Query("hiv_diagnoses", (2015,), level="state", places=("CT",))).table.set_index("id")["lo"].isna()["CT"]


def test_a_limit_counts_withheld_places_that_must_meet_it():
    """1 to 4 is fewer than 5, so all 21 suppressed counties and the 45 zeros belong; "more than 3" is uncertain."""
    from dataclasses import replace
    q = replace(WI, value="cases", limits=(Limit("cases", "<", 5),))
    assert len(query.view(query.run(q), True)) == 66
    n = query.count_table(query.run(replace(q, kind="count", limits=(Limit("cases", ">", 3),))))
    assert (n.loc["WI", "meets"], n.loc["WI", "could_meet"], n.loc["WI", "counties"]) == (6, 27, 72)


def test_places_tied_with_the_last_one_are_kept(monkeypatch):
    toy(monkeypatch, [(str(i), "WI", 2018, c, 100_000) for i, c in enumerate([9, 7, 7, 5])])
    assert len(query.view(query.run(Query("hiv_diagnoses", (2018,), states=("WI",), top=2)))) == 3


def test_only_fixed_values_reach_the_sql():
    for bad in (dict(measure="hiv' OR 1=1 --"), dict(states=("WI') --",)), dict(places=("Dane",)), dict(order="desc; DROP"),
                dict(limits=(Limit("rate", "> 0 OR", 1),)), dict(years=("2018",)), dict(status="x' --"), dict(top=0)):
        with pytest.raises(ValueError):
            Query(**{"measure": "chlamydia", "years": (2018,), **bad})


def test_the_printed_sql_runs_in_a_new_duckdb():
    import duckdb
    con = duckdb.connect()
    con.execute(query.view_sql())
    assert len(con.execute(query.sql(WI)).fetchall()) == 72


# ---- reading the question ------------------------------------------------------------------------------------------------------
def test_every_question_in_the_file_is_read_as_its_answer_key_says():
    """With only the action from the model, except where the question's words leave a setting open."""
    for item in LOOKUPS:
        status = {"status": q["status"] for q in item.get("queries", []) if "status" in q}
        verdict, got = eval_planner.score_lookup(item, {"action": "lookup", "states": [], **status})
        assert verdict == "right", (item["question"], got.queries, got.problems)
        assert planner.describe(got)


@pytest.mark.parametrize("question, says", [
    ("Highest HIV rates among women in Ohio in 2020", "broken down by women"),
    ("Highest HIV rates among people over 50 in Ohio in 2020", "broken down by people over 50"),
    ("Chlamydia in 15-24 year olds in Ohio counties in 2020", "broken down by"),
    ("Which wealthy Ohio counties have the highest chlamydia rates?", 'select by "wealthy"'),
    ("Which counties have higher syphilis rates than Milwaukee County in 2022?", "compare other counties"),
    ("Which county in Wisconsin had 112 HIV diagnoses in 2018?", "What is 112 for?"),
    ("What percent of Wisconsin's syphilis cases were in Milwaukee County in 2021?", "shares or percentages"),
    ("Chlamydia rate in Dane County, Wisconsin two years ago", "years as numbers"),
    ("Highest syphilis rates in Texas outside Harris County in 2022", "leave places out"),
    ("What was the HIV diagnosis rate in Miami, Florida in 2019?", "Miami-Dade County"),
    ("What is Shelby County's syphilis rate?", "Which state?"),
    ("Which Ohio counties had the smallest increase in syphilis from 2010 to 2020?", "not the smallest"),
    ("fastest growing syphilis counties in Texas", "from which year"),
    ("Highest chlamydia rate in Wisconsin in 2031", "ask for a forecast"),
    ("What is the HIV rate in the US?", "Which county or state?"),
    ("Rank Wisconsin counties by tuberculosis", "Which infection?"),
])
def test_what_a_query_cannot_do_is_a_problem(question, says):
    a = ask(question, counties=["Miami"] if "Miami" in question else [])
    assert not a.ready and not a.queries and any(says in p for p in a.problems), a.problems
    assert "Not answered" in planner.describe(a)


@pytest.mark.parametrize("question, states, places", [     # misread while this was built
    ("Every Colorado county where HIV diagnoses were suppressed in 2022", ("CO",), ()),
    ("Rank all counties in Wisconsin by chlamydia rate in 2020", ("WI",), ()),
    ("Which Louisiana parishes had the highest syphilis rates in 2023?", ("LA",), ()),
    ("Chlamydia in Green Lake County, Wisconsin in 2019", ("WI",), ("55047",)),
    ("chlamydia in washington county, oregon 2020", ("OR",), ("41067",)),
    ("Where does Milwaukee County rank among all counties for chlamydia in 2022?", (), ("55079",)),
    ("Chlamydia in St. Louis, Missouri in 2021", ("MO",), ("29189", "29510")),
])
def test_the_places_of_a_question(question, states, places):
    q, = ask(question).queries
    assert (q.states, q.places) == (states, places)


def test_the_question_s_words_win_over_the_model():
    q, = ask("Which five Ohio counties had the lowest chlamydia rates in 2019?", order="highest", top=3, value="cases",
             level="state", states=["PA"]).queries
    assert (q.order, q.top, q.value, q.level, q.states) == ("lowest", 5, "rate", "county", ("OH",))


def test_a_state_only_the_model_names_is_not_used():
    a = ask("Which counties have the most chlamydia?", states=["TX"])
    assert not a.ready and "Texas" in a.problems[0]
