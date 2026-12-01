"""Hang detection (Seth, 2026-11-23: "In the case that a process is hung (for 30 seconds), throw a message 'Error:
Check terminal for any error codes'").

A long run is not the same as a hung run: the multiply imputed STI Index takes minutes and is healthy all the while. So
the rule is about progress, not elapsed time. Every long computation calls `beat()` as it works (each imputation, each
regression design, each forecast year of each model, each report figure and page). A job that goes HANG_SECONDS
without a beat is hung. Three layers watch for it:

1. Background jobs (the ExtendedTask runs and the report downloads, which run in worker threads): each runs inside
   `job(label, session_id)`. The app polls `stalled(session_id)` every two seconds; a stalled job puts MESSAGE on screen
   and writes a diagnostic to the terminal: the job, its last recorded step, the seconds since, and the stack of the
   worker thread at that moment, which is where it is stuck. If the job beats again the message is withdrawn and the
   terminal says it recovered. An exception inside a job prints its full traceback to the terminal as well.
2. The server's event loop: `start_loop_monitor()` runs a one-second pulse on the loop and a daemon thread that checks
   it. If the loop has not pulsed for HANG_SECONDS (something blocked the main thread), every thread's stack is
   written to the terminal. The browser cannot be told from the server then, which is why there is layer 3.
3. The browser (CLIENT_JS): if the session stays busy for HANG_SECONDS, or the connection drops, the page shows
   MESSAGE in a banner. This works even when the server cannot answer.

beat() is a no-op outside a job (tests, scripts/make_report.py), so the computing code carries it at no cost.

# R: there is no direct equivalent in R Shiny; the nearest is promises + later::later() polling a heartbeat file
#    written by the future, with rlang::trace_back() / sys.calls() for the stack.
"""
from __future__ import annotations

import asyncio
import contextvars
import faulthandler
import itertools
import sys
import threading
import time
import traceback
from contextlib import contextmanager
from dataclasses import dataclass, field

from .config import HANG_SECONDS

MESSAGE = "Error: Check terminal for any error codes"

_current: contextvars.ContextVar = contextvars.ContextVar("stif_job", default=None)
_jobs: dict[int, "Job"] = {}
_lock = threading.Lock()
_ids = itertools.count(1)


@dataclass
class Job:
    id: int
    label: str
    session: str | None
    started: float = field(default_factory=time.monotonic)
    last_beat: float = field(default_factory=time.monotonic)
    step: str = "starting"
    thread: int | None = None
    status: str = "running"              # running | done | failed
    reported: bool = False               # a hang message is on screen for this job

    def idle(self, now: float | None = None) -> float:
        return (now or time.monotonic()) - self.last_beat


def _log(text: str) -> None:
    sys.stderr.write(text.rstrip() + "\n")
    sys.stderr.flush()


@contextmanager
def job(label: str, session: str | None = None):
    """Run a block as a watched job. Use inside the worker thread (asyncio.to_thread copies the context, so beats from
    any code the block calls reach this job).
    # R: withCallingHandlers(expr, error = function(e) { message(conditionMessage(e)); print(sys.calls()) })"""
    j = Job(next(_ids), label, session, thread=threading.get_ident())
    with _lock:
        for k in [k for k, v in _jobs.items() if v.status != "running" and v.idle() > 600]:
            _jobs.pop(k, None)                                    # forget finished jobs after ten minutes
        _jobs[j.id] = j
    token = _current.set(j)
    try:
        yield j
        j.status = "done"
    except BaseException as exc:
        j.status = "failed"
        _log(f"\n[stif] {label}: {type(exc).__name__}: {exc}\n" + "".join(traceback.format_exc()))
        raise
    finally:
        j.last_beat = time.monotonic()
        if j.reported:
            _log(f"[stif watchdog] {label} {'finished' if j.status == 'done' else 'stopped with an error'} after "
                 f"{time.monotonic() - j.started:.0f} s.")
        _current.reset(token)


def log_exception(label: str) -> str:
    """Print the traceback of the exception being handled to the terminal; return a one-line summary for the screen."""
    et, ev, _ = sys.exc_info()
    _log(f"\n[stif] {label}: {et.__name__ if et else 'error'}: {ev}\n" + traceback.format_exc())
    return f"{MESSAGE}. {label} stopped: {et.__name__ if et else 'error'}: {ev}"


async def run_in_job(label: str, session: str | None, fn, *args, **kwargs):
    """fn(*args, **kwargs) in a worker thread, as a watched job (report downloads and other long calls), so the
    event loop stays free and the watchdog can report a stall."""
    def work():
        with job(label, session):
            return fn(*args, **kwargs)
    return await asyncio.to_thread(work)


def beat(step: str | None = None) -> None:
    """Record progress for the current job (a no-op outside one)."""
    j = _current.get()
    if j is None:
        return
    j.last_beat = time.monotonic()
    j.thread = threading.get_ident()
    if step:
        j.step = step


def current_step(session: str | None, label_prefix: str = "") -> str | None:
    """The last recorded step of the newest running job of a session (for progress captions)."""
    with _lock:
        js = [j for j in _jobs.values() if j.session == session and j.status == "running"
              and j.label.startswith(label_prefix)]
    return max(js, key=lambda j: j.started).step if js else None


def stalled(session: str | None, seconds: float = HANG_SECONDS) -> list[Job]:
    """Running jobs of a session with no beat for `seconds`."""
    now = time.monotonic()
    with _lock:
        return [j for j in _jobs.values() if j.session == session and j.status == "running" and j.idle(now) >= seconds]


def recovered(session: str | None, seconds: float = HANG_SECONDS) -> list[Job]:
    """Jobs whose hang message is on screen but which have since beaten again or finished."""
    now = time.monotonic()
    with _lock:
        return [j for j in _jobs.values() if j.session == session and j.reported
                and (j.status != "running" or j.idle(now) < seconds)]


def report_hang(j: Job) -> str:
    """Write the diagnostic for a hung job to the terminal (stack of its worker thread) and return a one-line summary."""
    frame = sys._current_frames().get(j.thread) if j.thread else None
    stack = "".join(traceback.format_stack(frame)) if frame is not None else "  (the worker thread has ended)\n"
    _log(f"\n[stif watchdog] {MESSAGE}\n"
         f"[stif watchdog] '{j.label}' has made no progress for {j.idle():.0f} s (running {time.monotonic() - j.started:.0f}"
         f" s). Last step: {j.step}.\n[stif watchdog] Where the worker thread is now:\n{stack}"
         "[stif watchdog] The job keeps running; this message is withdrawn if it moves again.\n")
    return f"{j.label}: no progress for {j.idle():.0f} s (last step: {j.step})."


def note_recovered(j: Job) -> None:
    if j.status == "running":
        _log(f"[stif watchdog] '{j.label}' is moving again (step: {j.step}).")


# ---------------------------------------------------------------------------------------------------------------------
# Layer 2: the event loop
# ---------------------------------------------------------------------------------------------------------------------
_loop_pulse = {"t": time.monotonic(), "started": False, "reported": False}


_runtime_logged = {"done": False}


def runtime_summary() -> str:
    """One line on the compute the process has: visible CPUs, the container's CPU quota (cgroup v2 cpu.max or v1
    cfs_quota), and each BLAS / OpenMP thread pool with its thread count (D-67).
    # R: parallel::detectCores(); RhpcBLASctl::blas_get_num_procs()"""
    import os
    parts = [f"cpu_count={os.cpu_count()}"]
    if hasattr(os, "sched_getaffinity"):
        parts.append(f"affinity={len(os.sched_getaffinity(0))}")
    quota = None
    for path in ("/sys/fs/cgroup/cpu.max", "/sys/fs/cgroup/cpu/cpu.cfs_quota_us"):
        try:
            with open(path) as fh:
                quota = fh.read().strip()
            parts.append(f"cpu_quota[{path.rsplit('/', 1)[-1]}]={quota}")
            break
        except OSError:
            continue
    try:
        from threadpoolctl import threadpool_info
        pools = [f"{p.get('internal_api')}:{p.get('num_threads')}" for p in threadpool_info()]
        parts.append("threadpools=" + (",".join(pools) or "none loaded"))
    except Exception as exc:                          # diagnostic only: never stop the app for it
        parts.append(f"threadpools=unavailable ({type(exc).__name__})")
    parts.append("OPENBLAS_NUM_THREADS=" + os.environ.get("OPENBLAS_NUM_THREADS", "unset"))
    return " ".join(parts)


def log_runtime() -> None:
    """Write runtime_summary() to the terminal (the server log on Connect Cloud) once per process."""
    if _runtime_logged["done"]:
        return
    _runtime_logged["done"] = True
    _log(f"[stif] runtime: {runtime_summary()}")


def start_loop_monitor(seconds: float = HANG_SECONDS) -> None:
    """Start (once per process) a pulse on the running asyncio loop and a daemon thread that checks it."""
    if _loop_pulse["started"]:
        return
    try:
        loop = asyncio.get_running_loop()
    except RuntimeError:
        return
    _loop_pulse["started"] = True
    _loop_pulse["t"] = time.monotonic()

    async def pulse():
        while True:
            _loop_pulse["t"] = time.monotonic()
            await asyncio.sleep(1)

    loop.create_task(pulse())

    def check():
        while True:
            time.sleep(2)
            late = time.monotonic() - _loop_pulse["t"]
            if late >= seconds and not _loop_pulse["reported"]:
                _loop_pulse["reported"] = True
                _log(f"\n[stif watchdog] {MESSAGE}\n[stif watchdog] The app's event loop has not responded for "
                     f"{late:.0f} s: something is blocking the main thread. Stacks of every thread:")
                faulthandler.dump_traceback(file=sys.stderr, all_threads=True)
            elif late < seconds and _loop_pulse["reported"]:
                _loop_pulse["reported"] = False
                _log("[stif watchdog] The event loop is responding again.")

    threading.Thread(target=check, name="stif-loop-watchdog", daemon=True).start()


# ---------------------------------------------------------------------------------------------------------------------
# Layer 3: the browser
# ---------------------------------------------------------------------------------------------------------------------
CLIENT_JS = r"""
(function () {
  var LIMIT = %(ms)d, timer = null;
  function banner(show, why) {
    var el = document.getElementById('stif-hang-banner');
    if (!el) {
      el = document.createElement('div');
      el.id = 'stif-hang-banner';
      el.className = 'alert alert-danger shadow';
      el.setAttribute('role', 'alert');
      el.style.cssText = 'position:fixed;top:4.2rem;left:50%%;transform:translateX(-50%%);z-index:2000;' +
                         'max-width:40rem;display:none;';
      document.body.appendChild(el);
    }
    if (show) {
      el.innerHTML = '<b>%(msg)s</b><div class="small mt-1">' + why + '</div>';
      el.style.display = 'block';
    } else {
      el.style.display = 'none';
    }
  }
  $(document).on('shiny:busy', function () {
    if (timer === null) {
      timer = setTimeout(function () {
        banner(true, 'The app has not answered for %(s)d seconds.');
      }, LIMIT);
    }
  });
  $(document).on('shiny:idle', function () {
    if (timer !== null) { clearTimeout(timer); timer = null; }
    banner(false);
  });
  $(document).on('shiny:disconnected', function () {
    if (timer !== null) { clearTimeout(timer); timer = null; }
    banner(true, 'The connection to the app was lost; the server may have stopped.');
  });
})();
""" % {"ms": int(HANG_SECONDS * 1000), "s": int(HANG_SECONDS), "msg": MESSAGE}
