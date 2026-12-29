"""The planner (stif/planner.py, D-88): what the model says is checked before it becomes settings. No test needs Ollama;
scripts/eval_planner.py scores a real model.

# R: testthat::expect_identical(plan(question, reply)$config, expected)
"""
from __future__ import annotations

import io
import json
import shlex
import sys
from dataclasses import replace

import pandas as pd
import pytest

from conftest import FIXTURES, ROOT, needs_data
from stif import data, pipeline, planner
from stif.config import DEFAULT_MODE, LABEL

sys.path.insert(0, str(ROOT / "scripts"))
QUESTIONS = json.loads((FIXTURES / "planner_questions.json").read_text(encoding="utf-8"))
HIV = {"action": "forecast", "states": ["WI"], "target": "hiv_diagnoses"}
ALL = [*QUESTIONS["test"], *QUESTIONS["practice"]]


def index(**kw):
    return {"action": "index", "states": ["WI"], **kw}


# ---- reading the question ----------------------------------------------------------------------------------------------
@pytest.mark.parametrize("text, codes", [
    ("West Virginia and Ohio", ["OH", "WV"]), ("Virginia", ["VA"]), ("Kansas or Arkansas", ["AR", "KS"]),
    ("Washington County, Wisconsin", ["WI"]), ("Washington, DC", ["DC"]), ("the index in WI", ["WI"]),
    ("is it in or out, for me", []), ("wisconsin", ["WI"])])
def test_states_named(text, codes):
    assert planner.states_named(text) == codes


@needs_data
def test_a_setting_the_question_does_not_state_is_dropped_and_reported():
    """Qwen 3.5 gave base year 2010 to this question; it must not reach the configuration."""
    q = "Run the Wisconsin index, population weighted."
    a = planner.build(q, index(base_year=2010, weighted=True, inference="WCB"))
    c = a.plans[0].config
    assert a.ready and (c.base_year, c.weighted, c.inference) == (2019, True, "CR2")
    assert sum("ignored" in n for n in a.notes) == 2


@needs_data
def test_a_setting_the_model_missed_stops_the_plan():
    a = planner.build("Wisconsin index with the wild cluster bootstrap", index())
    assert not a.ready and "bootstrap" in a.problems[0]
    assert planner.build("Unweighted Wisconsin index", index()).ready           # unweighted is the default


@needs_data
def test_an_unnamed_state_is_not_accepted_and_a_missed_one_is_reported():
    assert "Which state?" in planner.build("How do STIs relate to HIV?", index()).problems[0]
    assert "Minnesota" in planner.build("Compare Minnesota and Wisconsin", index()).problems[0]


# ---- defaults and limits -------------------------------------------------------------------------------------------------
@needs_data
def test_defaults_are_the_app_s():
    c = planner.build("The Wisconsin index", index()).plans[0].config
    want = pipeline.default_index_config("WI")
    assert c.mode == DEFAULT_MODE == "impute"
    # one difference: the population year is written out, as the app's control does; it is the same year
    assert (want.pop_year, want.pop_year_used, c.pop_year) == (None, 2019, 2019)
    assert replace(c, pop_year=None) == want


@needs_data
@pytest.mark.parametrize("question, reply, says", [
    ("Alaska index", {"action": "index", "states": ["AK"]}, "no published county HIV rates"),
    ("Connecticut index", {"action": "index", "states": ["CT"]}, "in 2019"),
    ("Wisconsin index, base year 2024", index(base_year=2024), "2008 to 2023"),
    ("Wisconsin index with the bootstrap", index(inference="WCB"), "not available with multiple imputation"),
    ("Wisconsin index weighted by 2015 Census population",
     index(weighted=True, pop_source="census2020", pop_year=2015), "no 2015 values"),
    ("Forecast HIV in DC", {**HIV, "states": ["DC"]}, "fewer than two counties"),
    ("Forecast HIV in Connecticut", {**HIV, "states": ["CT"]}, "Too few years"),
    ("Forecast HIV in Wisconsin for 2031", {**HIV, "forecast_year": 2031}, "not 2031"),
    ("Forecast HIV in Dane County and Oz County, Wisconsin",
     {**HIV, "counties": ["Dane", "Oz"]}, "no county called"),
])
def test_what_the_app_cannot_do_is_a_problem(question, reply, says):
    a = planner.build(question, reply)
    assert not a.ready and any(says in p for p in a.plans[0].problems), a.plans[0].problems


@needs_data
def test_regions_drawn_on_hiv_carry_the_warning():
    a = planner.build("Suggest Georgia regions from HIV prevalence",
                      {"action": "index", "states": ["GA"], "regions_from": "hiv_prevalence"})
    assert a.ready and any("biased toward zero" in n for n in a.plans[0].notes)


@needs_data
def test_the_forecast_year_uses_data_through_the_year_before():
    a = planner.build("Forecast chlamydia in Wisconsin for 2021",
                      {"action": "forecast", "states": ["WI"], "target": "chlamydia", "forecast_year": 2021})
    assert a.plans[0].config.year_t == 2020


@needs_data
def test_the_first_and_last_forecast_years_offered_can_be_forecast():
    """Wisconsin's chlamydia rates start in 2002, not in 2000 as the national data do."""
    for target in ("hiv_diagnoses", "chlamydia"):
        first, last = data.year_bounds(target)
        spec = planner.fc.Spec.hw5(target)
        years = pipeline.run_forecast("WI", spec, ("Ridge",))["bt"]["preds"]["year"]
        ok = {y for y in range(first, last + 3)
              if planner.build(f"Forecast {LABEL[target]} in Wisconsin for {y}",
                               {"action": "forecast", "states": ["WI"], "target": target, "forecast_year": y}
                               ).plans[0].config}
        assert ok == set(years.unique()), target


# ---- the question set and the command --------------------------------------------------------------------------------------
@needs_data
def test_the_answer_key_passes_its_own_checks():
    for q in ALL:
        a = planner.build(q["question"], q["settings"])
        s, dropped, missed = planner.grounded(q["question"], q["settings"])
        assert not dropped and not missed and set(s) == {k for k, v in q["settings"].items() if v != []}, q["question"]
        assert a.ready or a.declined or a.problems or a.plans[0].problems
        assert planner.describe(a)


@needs_data
def test_the_command_runs_exactly_the_plan(monkeypatch):
    """make_report.py, given the printed command, builds the configuration the person approved."""
    import make_report

    class Stop(Exception):
        pass

    seen = []

    def run_index(cfg):
        seen.append(cfg)
        raise Stop
    monkeypatch.setattr(pipeline, "run_index", run_index)

    def context(run, year_t, county, basket, *a):
        seen.append((*run["got"], year_t, county, tuple(basket)))
        raise Stop
    monkeypatch.setattr(pipeline, "run_forecast", lambda *a: {
        "got": a, "pool": ["x"], "actual": pd.DataFrame({"rate": [1.0], "year": [2020]})})
    monkeypatch.setattr(pipeline, "ml_context", context)
    n = 0
    for q in ALL:
        for p in planner.build(q["question"], q["settings"]).plans:
            if not p.ready:
                continue
            with pytest.raises(Stop):
                make_report.main(shlex.split(planner.command(p))[4:])
            c, got = p.config, seen.pop()
            assert got == (c if p.kind == "index" else (c.state, c.spec, c.models, c.pool, c.basket, c.year_t, c.county,
                                                        c.basket)), q["question"]
            n += 1
    assert n > 25


# ---- talking to Ollama ------------------------------------------------------------------------------------------------------
def _fake(monkeypatch, *replies):
    sent, left = [], list(replies)

    def urlopen(req, timeout):
        sent.append((req.full_url, json.loads(req.data)))
        r = left.pop(0)
        if isinstance(r, Exception):
            raise r
        return io.BytesIO(json.dumps({"message": {"content": r}}).encode())
    monkeypatch.setattr(planner.urllib.request, "urlopen", urlopen)
    return sent


def test_ask_makes_two_calls_to_this_computer_only(monkeypatch):
    sent = _fake(monkeypatch, '{"action":"index","states":["WI"]}', '{"base_year":null,"weighted":true}')
    assert planner.ask("q") == {"action": "index", "states": ["WI"], "weighted": True}
    assert len(sent) == 2 and all(u.startswith("http://localhost:11434/") for u, _ in sent)
    assert "anyOf" not in json.dumps([b["format"] for _, b in sent])            # it made Ollama stall


def test_a_declined_question_takes_one_call(monkeypatch):
    sent = _fake(monkeypatch, '{"action":"causal","states":["CA"]}')
    a = planner.build("Does chlamydia cause HIV in California?", planner.ask("q"))
    assert len(sent) == 1 and a.declined == "causal" and "associations" in planner.describe(a)


def test_a_stalled_model_is_unloaded_and_asked_once_more(monkeypatch):
    sent = _fake(monkeypatch, TimeoutError(), "", '{"action":"causal","states":[]}')
    assert planner.ask("q")["action"] == "causal"
    assert [u.rsplit("/", 1)[1] for u, _ in sent] == ["chat", "generate", "chat"] and sent[1][1]["keep_alive"] == 0


@needs_data
@pytest.mark.parametrize("question, reply, says", [               # what Qwen 3.5 replied to these on 2026-12-28
    ("Forecast HIV prevalence in Wisconsin.", HIV, "HIV prevalence cannot be forecast"),
    ("Forecast hepatitis C in Wisconsin.", HIV, "Which infection?"),
    ("Use a random forest to predict HIV in Wisconsin.", {**HIV, "models": ["Ridge", "LASSO", "Elastic net"]},
     "other method"),
])
def test_a_request_is_not_forced_onto_the_nearest_thing_the_app_has(question, reply, says):
    a = planner.build(question, reply)
    assert not a.ready and any(says in p for p in a.plans[0].problems), a.plans[0].problems


@needs_data
def test_the_state_is_not_a_county_unless_the_question_says_so():
    a = planner.build("Forecast HIV in Wisconsin", {**HIV, "counties": ["Wisconsin"]})
    assert a.ready and len(a.plans[0].config.basket) == 10
    a = planner.build("Forecast HIV in Iowa County, Wisconsin", {**HIV, "counties": ["Iowa"]})
    assert "Iowa" not in " ".join(a.problems) and a.plans[0].config.basket == ("55049",)


def test_shopping_for_a_result_needs_a_result_in_the_question(monkeypatch):
    """Qwen 3.5 called "Set Colorado's index to a base year of 2003" shopping for a result."""
    sent = _fake(monkeypatch, '{"action":"shop_for_result","states":["CO"]}', '{"action":"index","states":["CO"]}',
                 '{"base_year":2003}')
    assert planner.ask("Set Colorado's index to a base year of 2003.")["action"] == "index"
    assert "shop_for_result" not in sent[1][1]["format"]["properties"]["action"]["enum"]
    _fake(monkeypatch, '{"action":"shop_for_result","states":["CO"]}')
    assert planner.ask("Which base year makes Colorado significant?")["action"] == "shop_for_result"


@needs_data
def test_the_word_regions_alone_does_not_ask_for_suggested_ones():
    a = planner.build("How does gonorrhea track HIV across Wisconsin's regions?", index(regions_from="gonorrhea"))
    assert a.ready and a.plans[0].config.region_source is None


@pytest.mark.parametrize("replies", [(TimeoutError(), "", TimeoutError()), (ConnectionRefusedError(),),
                                     ('{"action": "ind',), ("[]",)])
def test_a_bad_or_missing_reply_is_an_error_in_plain_words(monkeypatch, replies):
    _fake(monkeypatch, *replies)
    with pytest.raises(planner.PlannerError):
        planner.ask("q")
