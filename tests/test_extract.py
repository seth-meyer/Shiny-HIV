"""queryextract (stif/extract.py, D-90): the figures a question asks for are found, the command is the only thing run, and
what is printed is what the report's own tables hold.

# R: testthat::expect_equal(extracted$slope, report_table$slope)
"""
from __future__ import annotations

import io
import json
import subprocess
import sys
import zipfile

import pytest

from conftest import ROOT, needs_data
from stif import extract, pipeline, planner
from stif.config import HIV_MEASURES, LABEL, STIS
from stif.extract import Target

sys.path.insert(0, str(ROOT / "scripts"))
RUN = "uv run python scripts/make_report.py index --state CA --mode exclude"


# ---- which figures a question asks to see ------------------------------------------------------------------------------
@needs_data
@pytest.mark.parametrize("text, want", [
    ("What is the HIV index OLS coefficient on the default regions in California, for Region 2?", Target("slope", ("R2",))),
    ("What is the slope of HIV diagnoses on syphilis in regions 1 and 3 of California?",
     Target("slope", ("R1", "R3"), ("hiv_diagnoses",), ("syphilis",))),
    ("How strong is the link between chlamydia and HIV prevalence in the Bay Area, California?",
     Target("slope", ("R2",), ("hiv_prevalence",), ("chlamydia",))),
    ("What is the partial R2 for gonorrhea in California?", Target("slope", (), (), ("gonorrhea",))),
    ("What are the base-year rates in region two of California?", Target("base_rate", ("R2",))),
    ("Generate a choropleth image of HIV diagnoses in California, base year 2015.", Target("map", (), ("hiv_diagnoses",))),
    ("Is chlamydia associated with HIV in California?", None),
    ("Draw California's regions from chlamydia rates, regions 2010 to 2015", None)])
def test_figures_named(text, want):
    [plan] = planner.build(text, {"action": "index", "states": ["CA"]}).plans
    assert plan.figures == want


@needs_data
def test_a_region_the_plan_lacks_is_a_problem():
    ans = planner.build("What is the slope in Region 7 of California?", {"action": "index", "states": ["CA"]})
    assert not ans.ready and "not R7" in ans.plans[0].problems[0]


@needs_data
def test_a_map_question_goes_to_the_index_and_its_year_is_the_base_year(monkeypatch):
    replies = iter([{"action": "lookup", "states": ["MN"]}, {"base_year": None}])
    monkeypatch.setattr(planner, "_chat", lambda *a: next(replies))
    q = "Map chlamydia in Minnesota in 2012"
    ans = planner.build(q, planner.ask(q))
    assert ans.ready and ans.plans[0].config.base_year == 2012 and ans.plans[0].figures == Target("map", (), (), ("chlamydia",))
    replies = iter([{"action": "lookup", "states": ["IL"]}, {}])
    q = "Give the confidence interval for region 4 in Illinois"
    assert planner.build(q, planner.ask(q)).plans[0].figures == Target("slope", ("R4",))
    two = planner.build("Map chlamydia in Minnesota in 2012 and 2015", {"action": "index", "states": ["MN"]})
    assert not two.ready and "maps one year" in two.problems[0]


@needs_data
def test_ols_coefficient_is_not_the_2024_method():
    q = "What is the OLS coefficient in California?"
    assert planner.build(q, {"action": "index", "states": ["CA"], "sti_2024": "ols"}).plans[0].config.sti_forecast == "ml"
    q = "Run California with the 2024 STI values from OLS"
    assert planner.build(q, {"action": "index", "states": ["CA"], "sti_2024": "ols"}).plans[0].config.sti_forecast == "ols"


@needs_data
def test_suppressed_means_hiv_unless_the_question_says_otherwise():
    reply = {"action": "lookup", "states": ["GA"], "status": "suppressed", "count_counties": True}
    ans = planner.build("How many suppressed counties are there in Georgia in 2017? How many zero counties in 2018?", reply)
    assert ans.ready and [(q.measure, q.years, q.kind) for q in ans.queries] == [
        ("hiv_diagnoses", (2017,), "count"), ("hiv_diagnoses", (2018,), "count")]
    assert "taken as HIV diagnoses" in ans.notes[0]
    ans = planner.build("How many suppressed HIV prevalence counties are there in Georgia in 2017?", reply)
    assert [q.measure for q in ans.queries] == ["hiv_prevalence"] and not ans.notes
    ans = planner.build("Which counties were suppressed in Georgia in 2017 and zero in 2018?", reply)
    assert not ans.ready and "one at a time" in ans.problems[0]


# ---- the command -------------------------------------------------------------------------------------------------------
def test_the_command_is_taken_quoted_or_as_words():
    want = ["index", "--state", "CA", "--mode", "exclude"]
    assert extract.parse_command([RUN]) == extract.parse_command(RUN.split()) == want


@pytest.mark.parametrize("bad", ["rm -rf reports", "python other.py index", "uv run python scripts/make_report.py",
                                 "uv run python scripts/make_report.py lasso", RUN + " --assets /tmp", RUN + " --out=x.pdf",
                                 "uv run python ../scripts/make_report.py index --state CA", ""])
def test_any_other_command_is_refused(bad, monkeypatch):
    monkeypatch.setattr(extract.subprocess, "Popen", lambda *a, **k: pytest.fail("ran something"))
    assert extract.answer([bad]) == 1


def test_shell_characters_are_plain_text(monkeypatch):
    """The arguments go to Python as a list, so "; rm" is an argument make_report.py rejects."""
    seen = {}

    def popen(args, **kw):
        seen.update(args=args, kw=kw)
        raise extract.ExtractError("stop")
    monkeypatch.setattr(extract.subprocess, "Popen", popen)
    assert extract.answer([RUN + "; rm x"]) == 1
    assert not seen["kw"].get("shell") and seen["args"][1].endswith("scripts/make_report.py") and "rm" in seen["args"]


def test_the_printed_queryextract_line_gives_the_same_target(monkeypatch):
    import extract_report
    got = []
    monkeypatch.setattr(extract, "answer", lambda command, target: got.append((extract.parse_command(command), target)) or 0)
    t = Target("slope", ("R1", "R3"), ("hiv_diagnoses",), ("syphilis", "chlamydia"))
    assert extract_report.main([*t.flags(), *RUN.split()]) == extract_report.main([*t.flags(), RUN]) == 0
    assert got == [(extract.parse_command([RUN]), t)] * 2


# ---- what is read out of a report --------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def report(ca_index, tmp_path_factory):
    folder = tmp_path_factory.mktemp("extract")
    zbytes, _ = pipeline.index_assets(ca_index, archive=False)
    zipfile.ZipFile(io.BytesIO(zbytes)).extractall(folder)
    home = next(p.parent for p in folder.glob("*/record.json"))
    return extract.Report("index", home, json.loads((home / "record.json").read_text(encoding="utf-8")), None)


@needs_data
def test_slopes_shown_are_the_runs_own(report, ca_index):
    text, files = extract.read(report, Target("slope", ("R2",)))
    rows = [line for line in text.splitlines() if " R2 " in line]
    res = ca_index["res"]
    r = res["results"]
    r = r[(r["sample"] == res["main_sample"]) & (r["region"] == "R2")].set_index(["hiv", "sti"])
    fe = res["results_twfe"]
    fe = fe[(fe["sample"] == res["main_sample"]) & (fe["region"] == "R2")].set_index(["hiv", "sti"])
    assert len(rows) == len(r) == 6 and not files
    for (hiv, sti), x in r.iterrows():
        [line] = [w for w in rows if w.split("R2 ")[0].split() == [*LABEL[hiv].split(), *LABEL[sti].split()]]
        two = fe.loc[(hiv, sti)]
        assert f" {x.slope:.2f} [{x.ci_l:.2f}, {x.ci_u:.2f}]" in line and f" {x.df:.1f} " in line
        assert line.endswith(f" {two.slope:.2f} [{two.ci_l:.2f}, {two.ci_u:.2f}]")
    assert "6 of the report's 24 slopes" in text and report.record["config_hash"] in text


@needs_data
def test_the_other_figures_of_an_index_report(report, tmp_path, monkeypatch):
    monkeypatch.setattr(extract, "REPORTS_DIR", tmp_path)
    text, _ = extract.read(report, Target("slope", ("R1",), HIV_MEASURES[:1], STIS[:1]))
    assert sum(" R1 " in line for line in text.splitlines()) == 1
    text, _ = extract.read(report, Target("base_rate", ("R4",)))
    assert sum(line.startswith("  R") and "Region" not in line for line in text.splitlines()) == 1
    text, files = extract.read(report, Target("map", (), ("hiv_diagnoses",)))
    assert [f.name.endswith("_map_HIV.png") for f in files] == [True]
    assert files[0].read_bytes() == report.figure("^HIV index by county")[1].read_bytes()
    assert len(extract.read(report, Target("map"))[1]) == 2
    with pytest.raises(extract.ExtractError):
        extract.read(report, Target("forecast"))
    with pytest.raises(extract.ExtractError):
        extract.read(report, Target("slope", ("R9",)))


# ---- y, n and c --------------------------------------------------------------------------------------------------------
def _answers(monkeypatch, *typed):
    import plan_analysis
    left, ran = list(typed), []
    monkeypatch.setattr("builtins.input", lambda prompt: left.pop(0))
    monkeypatch.setattr(extract, "answer", lambda command, target: ran.append((command, target)) or 0)
    ans = planner.build("What is the slope in Region 2 of California?", {"action": "index", "states": ["CA"]})
    code = plan_analysis.offer(ans)
    assert not left
    return code, ran, ans


@needs_data
def test_only_yes_runs(monkeypatch):
    code, ran, ans = _answers(monkeypatch, "", "what", "y")
    assert code == 0 and ran == [([planner.command(ans.plans[0])], Target("slope", ("R2",)))]
    assert _answers(monkeypatch, "n")[1] == []


@needs_data
def test_change_goes_through_the_settings_and_asks_again(monkeypatch):
    # base year, weighted, population source, population year, suppression, inference, 2024, regions
    code, ran, ans = _answers(monkeypatch, "c", "20155", "2015", "yes", "", "", "2", "wild cluster bootstrap", "", "", "y")
    c = ans.plans[0].config
    assert (c.base_year, c.weighted, c.pop_year, c.mode, c.inference) == (2015, True, 2015, "exclude", "WCB")
    assert ("Index base year", "2015", "your change") in ans.plans[0].rows and "--base-year 2015" in ran[0][0][0]


@needs_data
def test_a_change_that_cannot_run_cannot_be_approved(monkeypatch):
    # the bootstrap with imputation: "y" is not accepted until the setting is changed back
    code, ran, ans = _answers(monkeypatch, "c", "", "", "", "WCB", "", "", "y", "c", "", "", "", "default", "", "", "n")
    assert ran == [] and ans.ready


def test_make_report_keeps_no_second_zip():
    out = subprocess.run([sys.executable, str(ROOT / "scripts" / "make_report.py"), "index", "--help"], capture_output=True,
                         text=True)
    assert "--assets-only-there" in out.stdout
