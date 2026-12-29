"""queryextract (stif/extract.py, D-90): the figures a question asks for are found, the command is the only thing run, and
what is printed is what the report's own tables hold.

# R: testthat::expect_equal(extracted$slope, report_table$slope)
"""
from __future__ import annotations

import asyncio
import dataclasses
import io
import json
import subprocess
import sys
import time
import zipfile

import pytest
from PIL import Image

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


@needs_data
@pytest.mark.parametrize("text, want", [                 # (base year, years mapped from that run)
    ("Map HIV in Minnesota in 2014, 2015 and 2017", [(2014, None), (2015, None), (2017, None)]),
    ("Map HIV in Minnesota from 2014 to 2016", [(2014, None), (2015, None), (2016, None)]),
    ("Map HIV in Minnesota, base years 2014 and 2015", [(2014, None), (2015, None)]),
    ("Map HIV in Minnesota from 2014 to 2016, base year 2015", [(2015, [2014, 2015, 2016])]),
    ("Map HIV in Minnesota in 2014 and 2016 relative to 2010", [(2010, [2014, 2016])]),
    ("Map HIV in Minnesota in 2012 with 2010 as the base", [(2010, [2012])]),
    ("Map HIV in Minnesota, base year 2015", [(2015, None)]), ("Map HIV in Minnesota in 2015, base year 2015", [(2015, None)])])
def test_map_years_and_the_base_year(text, want):
    """No base year: one run per year, each its own base. A base year set apart: one run, whatever the model replied."""
    for reply in ({}, {"base_year": want[0][0]}):
        ans = planner.build(text, {"action": "index", "states": ["MN"], **reply})
        assert ans.ready and [(p.config.base_year, p.settings.get("map_years")) for p in ans.plans] == want
        assert len(ans.runs) == 1 and not any("no setting uses it" in n for n in ans.notes)
        for p, (base, years) in zip(ans.plans, want):
            args = extract.parse_command([planner.command(p)])
            assert args[args.index("--base-year") + 1] == str(base)
            assert (args[args.index("--map-years") + 1:] if years else None) == (list(map(str, years)) if years else None)


@needs_data
def test_a_map_year_without_values_is_a_problem():
    def plan(text):
        return planner.build(text, {"action": "index", "states": ["MN"]}).plans[0]
    assert "nothing to map in 2005" in plan("Map HIV in Minnesota in 2005 and 2015, base year 2015").problems[0]
    assert plan("Map chlamydia in Minnesota in 2023 and 2024, base year 2019").ready
    assert "show forecasts" in " ".join(plan("Map chlamydia in Minnesota in 2023 and 2024, base year 2019").notes)
    assert plan("Map HIV diagnoses in Minnesota in 2023 and 2024, base year 2019").ready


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
    monkeypatch.setattr(extract, "run", lambda *a, **k: pytest.fail("ran something"))
    assert extract.answer([bad]) == 1


def test_shell_characters_are_plain_text(monkeypatch):
    """The arguments go to Python as a list, so "; rm" is an argument make_report.py rejects."""
    seen = {}

    async def start(*args, **kw):
        seen.update(args=args, kw=kw)
        raise extract.ExtractError("stop")
    monkeypatch.setattr(extract.asyncio, "create_subprocess_exec", start)
    assert extract.answer([RUN + "; rm x"]) == 1
    assert seen["args"][1].endswith("scripts/make_report.py") and "rm" in seen["args"]


def test_the_printed_queryextract_line_gives_the_same_target(monkeypatch):
    import extract_report
    got = []
    monkeypatch.setattr(extract, "answer", lambda command, target: got.append((extract.parse_command(command), target)) or 0)
    t = Target("slope", ("R1", "R3"), ("hiv_diagnoses",), ("syphilis", "chlamydia"))
    assert extract_report.main([*t.flags(), *RUN.split()]) == extract_report.main([*t.flags(), RUN]) == 0
    assert got == [(extract.parse_command([RUN]), t)] * 2


def _year(y: int, extra: str = "") -> str:
    return f"{RUN} --base-year {y} --pop-year {y}{extra}"


def test_several_commands_must_differ_only_in_the_base_year():
    jobs = extract.parse_commands([_year(2016), _year(2014)])
    assert [j[j.index("--base-year") + 1] for j in jobs] == ["2014", "2016"]
    assert extract.parse_commands(RUN.split()) == extract.parse_commands([RUN]) == [extract.parse_command([RUN])]
    for bad in ([_year(2014), _year(2014)], [_year(2014), _year(2015, " --weighted")], [_year(2014), "rm scripts/make_report.py"],
                [_year(2014, " --map-years 2014 2015"), _year(2015, " --map-years 2014 2015")]):
        with pytest.raises(extract.ExtractError):
            extract.parse_commands(bad)


def test_only_maps_can_be_combined(monkeypatch):
    monkeypatch.setattr(extract, "run", lambda *a, **k: pytest.fail("ran something"))
    assert extract.answer([_year(2014), _year(2015)], Target("slope")) == 1
    assert extract.answer([_year(2014, " --map-years 2014 2015")], Target("slope")) == 1


# ---- several reports at once -------------------------------------------------------------------------------------------
def test_reports_run_together_up_to_the_limit_and_come_back_in_order(monkeypatch, tmp_path):
    now, most, kept = 0, 0, []

    async def build(args, folder, keep):
        nonlocal now, most
        now, most = now + 1, max(most, now + 1)
        kept.append(keep)
        await asyncio.sleep(0.02 * (7 - int(args[0])))          # the last starts first to finish
        now -= 1
        return args[0]
    monkeypatch.setattr(extract, "_build", build)
    assert extract.run([[str(i)] for i in range(6)], tmp_path, keep=False) == [str(i) for i in range(6)]
    assert most == extract.AT_ONCE and kept == [False] * 6


def test_one_failure_stops_the_other_runs(monkeypatch, tmp_path):
    """Real processes: the second fails at once, and the first, which would sleep for a minute, is ended."""
    started, real = [], asyncio.create_subprocess_exec

    async def start(*args, **kw):
        assert kw["env"]["SHINY_HIV_REPORT_ARCHIVE"] == "off"
        code = "import time; time.sleep(60)" if "2014" in args else "raise SystemExit('no such state')"
        started.append(await real(sys.executable, "-c", code, stdin=kw["stdin"], stdout=kw["stdout"], stderr=kw["stderr"]))
        return started[-1]
    monkeypatch.setattr(extract.asyncio, "create_subprocess_exec", start)
    began = time.time()
    with pytest.raises(extract.ExtractError, match="report for 2015 could not be built: no such state"):
        extract.run(extract.parse_commands([_year(2014), _year(2015)]), tmp_path, keep=False)
    assert time.time() - began < 20 and len(started) == 2 and all(j.returncode not in (None, 0) for j in started)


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


@needs_data
def test_maps_of_several_years_make_one_image(report, ca_index, tmp_path, monkeypatch):
    monkeypatch.setattr(extract, "REPORTS_DIR", tmp_path / "out")
    reps = [dataclasses.replace(report, record={**report.record, "index_base_year": y, "config_hash": f"hash{y}"})
            for y in (2014, 2015, 2016)]
    text, [path] = extract.combine(reps, Target("map", (), ("hiv_diagnoses",)))
    assert path.name.endswith("_sti_index_CA_maps_HIV_2014-2015-2016.png") and path.name in text and "hash2015" in text
    page, one = Image.open(path), Image.open(report.figure("^HIV index by county")[1]).convert("RGB")
    assert page.crop((0, 80, one.width, 80 + one.height)).tobytes() == one.tobytes()          # the report's own figure
    assert [r["config_hash"] for r in json.loads(page.text["Shiny-HIV configurations"])] == ["hash2014", "hash2015", "hash2016"]

    maps = report.folder.parent / "maps"                 # one run, one base year (make_report.py --map-years)
    maps.mkdir()
    for y in (2016, 2019):
        for what, png in pipeline.year_maps(ca_index, y).items():
            (maps / f"{what}_{y}.png").write_bytes(png)
    text, [path] = extract.combine([report], Target("map"))
    assert path.name.endswith("_maps_HIV_STI_2016-2019_base2019.png") and "one run with base year 2019" in text
    base = Image.open(maps / "HIV_2019.png").convert("RGB")
    assert base.tobytes() == one.tobytes()               # the base year's map is the one in the report


# ---- y, n and c --------------------------------------------------------------------------------------------------------
def _answers(monkeypatch, *typed, question="What is the slope in Region 2 of California?"):
    import plan_analysis
    left, ran = list(typed), []
    monkeypatch.setattr("builtins.input", lambda prompt: left.pop(0))
    monkeypatch.setattr(extract, "answer", lambda command, target: ran.append((command, target)) or 0)
    ans = planner.build(question, {"action": "index", "states": ["CA"]})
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


@needs_data
def test_changing_the_years_and_the_base_of_maps(monkeypatch):
    q = "Map HIV in California in 2014 and 2015"
    rest = [""] * 5                                      # weighted, suppression, inference, 2024, regions

    def runs(*typed, question=q):
        _, ran, ans = _answers(monkeypatch, "c", *typed, *rest, "y", question=question)
        return [(p.config.base_year, p.settings.get("map_years")) for p in ans.plans], ran, ans
    assert runs("", "")[0] == [(2014, None), (2015, None)]
    got, ran, _ = runs("", "2015")
    assert got == [(2015, [2014, 2015])] and len(ran) == 1 and "--map-years 2014 2015" in ran[0][0][0]
    got, ran, ans = runs("2016-2018", "")
    assert got == [(2016, None), (2017, None), (2018, None)] and len(ran) == 1 and len(ran[0][0]) == 3
    assert ("Index base year", "2016", "your change") in ans.plans[0].rows
    assert runs("", "each", question=q + ", base year 2010")[0] == [(2014, None), (2015, None)]
    assert runs("2012", "", question=q + ", base year 2010")[0] == [(2010, [2012])]


def test_make_report_keeps_no_second_zip():
    out = subprocess.run([sys.executable, str(ROOT / "scripts" / "make_report.py"), "index", "--help"], capture_output=True,
                         text=True)
    assert "--assets-only-there" in out.stdout
