"""D-55: CR2 is the index run's default inference (app, CLI and IndexConfig), each method has one spelling, and the
sidebar shows a message bubble while the bootstrap (or the placebo test, which runs it) is selected.

# R: testthat::expect_equal(cfg$inference, "CR2"); match.arg(toupper(x), c("WCB", "CR2", "PLACEBO")) for the spelling;
#    the bubble is a conditionalPanel("input.inference !== 'CR2'", ...).
"""
from __future__ import annotations

import argparse
import importlib.util
import re

import pytest

from conftest import ROOT, needs_data


def test_cr2_is_the_default_inference():
    from stif import sti_index as si
    from stif.config import DEFAULT_INFERENCE
    assert DEFAULT_INFERENCE == "CR2"
    assert si.IndexConfig(state="CA", assignment=()).inference == "CR2"
    spec = importlib.util.spec_from_file_location("make_report", ROOT / "scripts" / "make_report.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    ap = argparse.ArgumentParser()
    mod._index_args(ap)
    assert si.IndexConfig(state="CA", assignment=(), inference=ap.parse_args([]).inference).inference == "CR2"


@pytest.mark.parametrize("given, want", [("cr2", "CR2"), ("CR2", "CR2"), ("wcb", "WCB"), ("WCB", "WCB"),
                                         ("placebo", "placebo"), ("Placebo", "placebo")])
def test_every_spelling_maps_to_one_method(given, want):
    """regressions() takes the CR2 table only for exactly "CR2": the CLI's "cr2" used to return the WCB table."""
    from stif import sti_index as si
    assert si.IndexConfig(state="CA", assignment=(), inference=given).inference == want


def test_unknown_inference_is_refused():
    from stif import sti_index as si
    with pytest.raises(ValueError):
        si.IndexConfig(state="CA", assignment=(), inference="HC1")


@needs_data
def test_sidebar_defaults_to_cr2_and_shows_the_bootstrap_bubble():
    from shiny import ui
    from stif.tabs import index_tab
    html = ui.page_fluid(index_tab.panel_ui("ix")).render()["html"]
    assert re.findall(r'<input[^>]*name="ix-inference"[^>]*value="(\w+)"[^>]*checked', html) == ["CR2"]
    i = html.find('data-display-if="input.inference !== &apos;CR2&apos;" data-ns-prefix="ix-"')
    assert i > 0
    assert 'class="stif-bubble"' in html[i:i + 300] and "excluded or entered at a bound" in html[i:i + 600]
