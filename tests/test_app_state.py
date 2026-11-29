"""A run belongs to the state it was launched in (D-38): switching state clears the Forecasts and STI Index results,
and a new browser session starts clean. End-to-end in a headless browser; skipped without Playwright or Chrome.

# R: shinytest2::AppDriver$new(app)$set_inputs(state = "MN") then expect no plotted traces.
"""
from __future__ import annotations

import os
import shutil
import socket
import subprocess
import sys
import time
from pathlib import Path

import pytest

from conftest import needs_data

pytestmark = needs_data
ROOT = Path(__file__).resolve().parents[1]


def _free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


@pytest.fixture(scope="module")
def page_factory():
    sync_api = pytest.importorskip("playwright.sync_api")
    port = _free_port()
    proc = subprocess.Popen([sys.executable, "-m", "shiny", "run", "shiny-hiv-app.py", "--port", str(port)], cwd=ROOT,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    url = f"http://127.0.0.1:{port}/"
    for _ in range(60):
        try:
            socket.create_connection(("127.0.0.1", port), timeout=1).close()
            break
        except OSError:
            time.sleep(0.5)
    pw = sync_api.sync_playwright().start()
    chrome = shutil.which("google-chrome") or ("/usr/bin/google-chrome" if os.path.exists("/usr/bin/google-chrome")
                                               else None)
    try:
        browser = pw.chromium.launch(executable_path=chrome, headless=True, args=["--no-proxy-server"])
    except Exception as exc:                                  # no browser installed for Playwright
        pw.stop()
        proc.terminate()
        pytest.skip(f"no headless browser: {exc}")

    def new_page():
        page = browser.new_context(viewport={"width": 1500, "height": 1100}).new_page()
        page.goto(url, wait_until="networkidle")
        time.sleep(3)
        return page
    yield new_page
    browser.close()
    pw.stop()
    proc.terminate()


def _idle(page, button):
    time.sleep(1.5)
    page.wait_for_function(f"() => !document.querySelector('{button}')?.disabled", timeout=600_000)
    time.sleep(3)


def test_switching_state_clears_results_and_sessions_start_clean(page_factory):
    pg = page_factory()
    pg.locator("#state").select_option("DE")
    time.sleep(4)
    pg.get_by_role("button", name="Run forecasts").click()
    _idle(pg, "#fc-run")
    assert pg.locator("#fc-status").inner_text().strip() == ""              # Delaware's forecasts are shown
    pg.get_by_role("tab", name="STI Index").click()
    time.sleep(3)
    pg.locator("#ix-inference").get_by_label("CR2, Satterthwaite df").check()
    pg.get_by_role("button", name="Compute index").click()
    _idle(pg, "#ix-run")
    pg.locator("#ix-ix_tabs").get_by_role("tab", name="Trends", exact=True).click()
    time.sleep(2)
    assert pg.evaluate("() => (document.getElementById('ix-trends').data || []).length") > 0

    pg.locator("#state").select_option("MN")
    time.sleep(5)
    assert pg.evaluate("() => (document.getElementById('ix-trends').data || []).length") == 0
    assert "Compute index" in pg.locator("#ix-status1").inner_text()
    pg.get_by_role("tab", name="Forecasts").click()
    time.sleep(2)
    assert "Nothing is fitted" in pg.locator("#fc-status").inner_text()

    pg.locator("#state").select_option("DE")                              # going back does not bring it back
    time.sleep(4)
    assert "Nothing is fitted" in pg.locator("#fc-status").inner_text()

    fresh = page_factory()                                                  # another browser session
    assert fresh.locator("#state").input_value() == "CA"
    assert "Nothing is fitted" in fresh.locator("#fc-status").inner_text()
