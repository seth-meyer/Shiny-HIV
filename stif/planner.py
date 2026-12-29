"""Planner: a question in plain English -> Shiny-HIV settings, checked, for a person to approve (D-88).

A local language model (Ollama) does one thing here: it says which settings the question states. Everything else is
code. ask() gets the model's reply, held to a fixed shape; build() turns it into the configuration objects the app uses.

    - A setting the question does not state keeps the app's default, and every setting is shown with where it came from.
    - Small models fill in settings nobody asked for (Qwen 3.5 gave a base year of 2010 to a question with no year in
      it). So a year, state or county must appear in the question, and every other value needs its own words there
      (NAMED); a value that fails is dropped and the plan says so. Words with no setting to match them stop the plan
      (MUST).
    - A setting the app cannot honour is a problem, never a silent change; a plan with problems is not ready to run.
Nothing here fits a model or runs an analysis. Nothing in the app imports this file, and the question never leaves this
computer: _post() talks only to Ollama on localhost.

# R: reply <- ellmer::chat_ollama(model = "qwen3.5")$chat_structured(question, type = settings_type)
"""
from __future__ import annotations

import json
import re
import shlex
import urllib.error
import urllib.request
from dataclasses import dataclass, field

from . import data, pipeline
from . import forecast as fc
from . import region_suggest as rs
from . import sti_index as si
from .config import (DEFAULT_BASE_YEAR, DEFAULT_INFERENCE, DEFAULT_MODE, DEFAULT_STI_FORECAST, FORECAST_TARGETS,
                     HIV_MEASURES, LABEL, MIN_TRAIN_YEARS, MODELS, POOLS, POP_SOURCES, STATE_NAMES,
                     STI_FORECAST_METHODS, STIS, SUPPRESSION_MODES, WEIGHT_TYPES)

OLLAMA = "http://localhost:11434"
DEFAULT_MODEL = "qwen3.5"
BASE_YEARS = (2008, 2023)                # the limits of the app's "Index base year" control
SMALLEST_FOR_INTERVAL = rs.SMALLEST_REGION       # fewer counties: no cluster-robust interval (D-31)
FORECAST_COUNTIES = 10                   # the Forecasts tab opens on the 10 most populous counties (D-87)
YOU, DEFAULT, IMPLIED = "your question", "app default", "implied"

DECLINE = {
    "causal": "Shiny-HIV estimates associations between regional indexes; it cannot show that one infection causes "
              "another. Ask about the association instead.",
    "shop_for_result": "The planner does not choose settings by the result they give. Choose them from the research "
                       "question, then report every slope of the run.",
    "not_in_app": "Shiny-HIV has no such data or method. It covers county HIV diagnoses, HIV prevalence, chlamydia, "
                  "gonorrhea and P&S syphilis: a regional index with regressions, and one-year-ahead forecasts.",
}


class PlannerError(RuntimeError):
    """The model could not be reached or gave no usable reply. The message is shown to the user."""


# ---------------------------------------------------------------------------------------------------------------------
# What the model may say
# ---------------------------------------------------------------------------------------------------------------------
def _one(*values) -> dict:
    return {"type": "string", "enum": list(values)}


def _many(*values) -> dict:
    return {"type": "array", "items": _one(*values)}


NEIGHBOURS = {"same_infection": "own", "other_infections": "cov"}      # the model's word -> fc.Spec.spatial
# "other" and hiv_prevalence as a target are offered so that an impossible request reaches a check here, instead of
# being forced onto the nearest allowed value.
INDEX_FIELDS = {
    "base_year": {"type": "integer"},
    "weighted": {"type": "boolean"},
    "pop_source": _one(*POP_SOURCES),
    "pop_year": {"type": "integer"},
    "suppression": _one(*SUPPRESSION_MODES),
    "inference": _one("CR2", "WCB", "placebo"),
    "sti_2024": _one("ml", "ols", "none"),
    "regions_from": _one(*STIS, *rs.METRICS["hiv"]),
    "regions_first_year": {"type": "integer"},
    "regions_last_year": {"type": "integer"},
}
FORECAST_FIELDS = {
    "target": _one(*FORECAST_TARGETS, "hiv_prevalence"),
    "forecast_year": {"type": "integer"},
    "models": _many(*MODELS, "other"),
    "covariates": _many(*FORECAST_TARGETS, "none"),
    "interactions": _many(*fc.INTERACTION_LABELS),
    "neighbours": _many(*NEIGHBOURS),
    "neighbour_type": _one(*WEIGHT_TYPES),
    "pool": _one(*POOLS),
    "counties": {"type": "array", "items": {"type": "string"}},
}



def _shape(fields: dict) -> dict:
    """Every field is required; one the question does not state is null, or [] for a list. (With optional fields the
    model could not return to one it had passed, because Ollama holds the reply to the order of the shape. "anyOf"
    would be the other way to allow null, but it made Ollama 0.40.26 stall.)"""
    def nullable(v: dict) -> dict:
        return {**v, "type": [v["type"], "null"], **({"enum": [*v["enum"], None]} if "enum" in v else {})}
    f = {k: v if k == "action" or v["type"] == "array" else nullable(v) for k, v in fields.items()}
    return {"type": "object", "properties": f, "required": list(f)}


KIND_SCHEMA = _shape({"action": _one("index", "forecast", *DECLINE), "states": _many(*STATE_NAMES)})
SETTINGS_SCHEMA = {"index": _shape(INDEX_FIELDS), "forecast": _shape(FORECAST_FIELDS)}

# What the question must say for a value to be accepted. A value it does not support is dropped and reported. ANY is for
# a value that is the default or leads to a problem anyway.
ANY = "."
INFECTION = {"hiv_diagnoses": r"diagnos|\bhiv\b(?!\s+prevalence)", "hiv_prevalence": r"prevalence",
             "chlamydia": r"chlamydia", "gonorrhea": r"gonorrh", "syphilis": r"syphilis"}
EVERY = r"|\b(?:all|every|each|three|other|both)\b"
NEAR = r"neighbo|adjacent|border|surround|nearby|nearest|around|spatial|next to"
NAMED = {
    "weighted": {True: r"(?<!un)weigh|population", False: r"unweigh|weight"},
    "pop_source": {"atlas_total": r"atlas|total", "atlas_13plus": r"\b13\b|13\+|thirteen", "census2020": r"census",
                   "acs5": r"\bacs\b|american community"},
    "suppression": {"impute": r"imput", "exclude": r"exclu|drop|leav|left out|omit|without|remov|ignor", "mid": r"\bmid|2\.5",
                    "lower": r"lower|minimum|\b1 case|one case", "upper": r"upper|maximum|\b4 cases|four cases"},
    "inference": {"CR2": r"\bcr2\b|robust", "WCB": r"bootstrap|\bwcb\b", "placebo": r"placebo"},
    "sti_2024": {"ml": ANY, "ols": r"\bols\b|least squares",
                 "none": r"without|\bno\b|\bnot\b|n't|skip|exclu|leav|left out|omit"},
    "regions_from": INFECTION,
    "target": INFECTION,
    "models": {"Ridge": "ridge" + EVERY, "LASSO": "lasso" + EVERY, "Elastic net": "elastic" + EVERY, "other": ANY},
    "covariates": {**{k: v + r"|\bSTIs?\b" + EVERY for k, v in INFECTION.items()},
                   "none": r"only|\bno\b|without|\bown\b|just|alone"},
    "interactions": dict.fromkeys(fc.INTERACTION_LABELS, r"interact|product|times|×"),
    "neighbours": dict.fromkeys(NEIGHBOURS, NEAR),
    "neighbour_type": {"queen": r"contigu|adjacent|border|touch|shar", "knn": r"nearest",
                       "distance": r"distance|\bkm\b|miles"},
    "pool": {"state": ANY, "state_ring": NEAR + r"|out-of-state|across", "basket": r"only|just|these|those|selected"},
}
DRAW_REGIONS = r"suggest|dr[ae]w|built? from|based on .*rates|similar .*rates|group"     # "regions" alone is not enough
RESULT_WORDS = (r"signific|p-?value|\bp ?<|small|large|strong|big|high|low|best|until|whichever|positive|negative|"
                r"works?\b")
OTHER_METHOD = r"random forest|neural|arima|boost|prophet|bayes|deep learning|\bgam\b|transformer"
# Words that stop the plan when the reply has no setting to match them: it would otherwise run at the default.
MUST = {
    "weighted": r"(?<!un)weight", "pop_source": r"census|\bacs\b|american community",
    "suppression": r"suppress|imput|midpoint", "inference": r"bootstrap|\bwcb\b|\bcr2\b|placebo",
    "regions_from": r"suggest\w* (?:\w+ ){0,2}regions|data-driven", "models": r"lasso|elastic",
    "interactions": r"interact", "neighbours": r"spatial|neighbo", "neighbour_type": r"\bnearest",
    "pool": r"out-of-state",
}
FIELD_LABEL = {
    "base_year": "Index base year", "weighted": "Population-weighted", "pop_source": "Population source",
    "pop_year": "Population base year", "suppression": "Suppressed counts", "inference": "Inference",
    "sti_2024": "2024 STI values", "regions_from": "Regions", "regions_first_year": "First year for regions",
    "regions_last_year": "Last year for regions", "target": "Infection to forecast", "forecast_year": "Year forecast",
    "models": "Models", "covariates": "Covariates", "interactions": "Interactions", "neighbours": "Neighbour lags",
    "neighbour_type": "Neighbours are", "pool": "Training pool", "counties": "Counties shown",
}


def _options(d: dict) -> str:
    return "; ".join(f"{k} = {v}" for k, v in d.items())


INTRO = """You read one question about county HIV and STI data and report what it asks of the Shiny-HIV app.
Reply in JSON. Never answer the question itself.
"""


def kind_prompt() -> str:
    """Instructions for the first call: which analysis, and which states."""
    return INTRO + """
action is
  index             associations, trends or regressions between a regional STI index and HIV; also any request that sets a
                    base year, population weights, regions, suppressed or imputed counts, the bootstrap or placebo test
  forecast          predicting the rate of HIV, chlamydia, gonorrhea or syphilis in counties, by any method
or, when the request cannot be done:
  causal            asks whether one thing causes another, or for the effect of a policy
  shop_for_result   asks to try or pick settings until the result is significant, or for the settings that make it so
  not_in_app        needs data the app lacks (race, age, sex, income, other countries, or a disease that is not HIV,
                    chlamydia, gonorrhea or syphilis)
states lists the two-letter code of every state the question names, [] if it names none.

"Is gonorrhea related to HIV in Utah and Idaho?" -> {"action":"index","states":["UT","ID"]}
"Predict syphilis with LASSO" -> {"action":"forecast","states":[]}
"Iowa, with the placebo test and CR2, excluding suppressed counts" -> {"action":"index","states":["IA"]}
"Find a base year that makes the Iowa slope significant" -> {"action":"shop_for_result","states":["IA"]}"""


def settings_prompt(kind: str) -> str:
    """Instructions for the second call, built from the app's own option lists so they cannot drift from it."""
    head = INTRO + """
Report each setting the question states. Give null (or [] for a list) for every setting it does not state. Never guess.
"""
    if kind == "index":
        return head + f"""
base_year            the year the index is set to 1 (base year, reference year, relative to)
weighted             true if weighted by population, false if the question says unweighted
pop_source           {_options(POP_SOURCES)}
pop_year             year of the population used as weights, if it is given separately
suppression          suppressed HIV counts: {_options(SUPPRESSION_MODES)}. Dropping them or leaving them out is exclude
inference            CR2 = cluster-robust; WCB = wild cluster bootstrap; placebo = let the placebo test choose
sti_2024             ml = {STI_FORECAST_METHODS['ml']}; ols = {STI_FORECAST_METHODS['ols']}; none = do not forecast 2024
regions_from         only if the question asks to suggest or draw new regions from an infection's rates: that infection.
                     "Regions" or "regional" alone is not that
regions_first_year, regions_last_year   the years of rates used to draw those regions

"Show the Iowa index relative to 2012, unweighted, without the suppressed counts" -> base_year 2012, weighted false,
suppression "exclude", everything else null or []."""
    return head + f"""
target               the infection to forecast ("HIV" alone means hiv_diagnoses)
forecast_year        the year being predicted, only if the question gives it as a number
models               {', '.join(MODELS)}; other = any other method
covariates           the other infections used as predictors; ["none"] if only the target's own past is used
interactions         {_options(fc.INTERACTION_LABELS)}
neighbours           rates of neighbouring counties used as predictors: same_infection = the infection being forecast;
                     other_infections = the other infections
neighbour_type       {_options(WEIGHT_TYPES)}
pool                 counties the model is trained on: {_options(POOLS)}
counties             county names in the question, as written; the state is not a county

"Predict syphilis in Polk County, Iowa with LASSO" -> target "syphilis", models ["LASSO"], counties ["Polk"],
everything else null or [].
"Forecast chlamydia in Idaho from chlamydia in the counties around it" -> target "chlamydia",
neighbours ["same_infection"], everything else null or []."""


def _post(path: str, body: dict, timeout: float) -> dict:
    req = urllib.request.Request(f"{OLLAMA}/api/{path}", json.dumps(body).encode(),
                                 {"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.load(r)


def _chat(system: str, question: str, shape: dict, model: str, timeout: float) -> dict:
    """One reply held to `shape`. Temperature 0 and a fixed seed; no "thinking", which made Qwen 3.5 stall with a fixed
    shape; no presence penalty, a default of that model which distorts JSON. If no reply comes in `timeout` seconds the
    model is unloaded and asked once more: the first call after a load takes up to 12 s, the others 1 to 6.
    # R: httr2::request(url) |> req_body_json(body) |> req_perform() |> resp_body_json()"""
    body = {"model": model, "stream": False, "think": False, "format": shape, "keep_alive": "10m",
            "messages": [{"role": "system", "content": system}, {"role": "user", "content": question}],
            "options": {"temperature": 0, "seed": 1, "num_ctx": 8192, "num_predict": 600, "presence_penalty": 0}}
    try:
        try:
            text = _post("chat", body, timeout)["message"]["content"]
        except TimeoutError:                     # Ollama's runner can lock up; unloading the model frees it
            _post("generate", {"model": model, "keep_alive": 0}, timeout)
            text = _post("chat", body, 2 * timeout)["message"]["content"]          # allows for loading it again
    except urllib.error.HTTPError as exc:
        raise PlannerError(f"Ollama refused the request: {exc.read().decode(errors='replace')[:300]}") from exc
    except OSError as exc:                       # includes URLError and a second timeout
        raise PlannerError(f"No reply from Ollama at {OLLAMA} ({exc}). Is it running, and is {model} "
                           "downloaded?") from exc
    try:
        out = json.loads(text)
    except json.JSONDecodeError as exc:
        raise PlannerError(f"The model's reply was not complete JSON: {text[:200]!r}") from exc
    if not isinstance(out, dict):
        raise PlannerError(f"The model's reply was not a set of settings: {text[:200]!r}")
    return out


def ask(question: str, model: str = DEFAULT_MODEL, timeout: float = 20) -> dict:
    """The model's reading of a question, in two calls: which analysis and states, then that analysis's settings.
    Settings the question does not state are left out. "Shopping for a result" is accepted only when the question speaks
    of a result; otherwise the first call is repeated without that choice."""
    out = _chat(kind_prompt(), question, KIND_SCHEMA, model, timeout)
    if out.get("action") == "shop_for_result" and not re.search(RESULT_WORDS, question, re.I):
        others = _one("index", "forecast", *(k for k in DECLINE if k != "shop_for_result"))
        shape = {**KIND_SCHEMA, "properties": {**KIND_SCHEMA["properties"], "action": others}}
        out = _chat(kind_prompt(), question, shape, model, timeout)
    kind = out.get("action")
    if kind in SETTINGS_SCHEMA:
        out |= _chat(settings_prompt(kind), question, SETTINGS_SCHEMA[kind], model, timeout)
    return {k: v for k, v in out.items() if v is not None and (v != [] or k == "states")}


# ---------------------------------------------------------------------------------------------------------------------
# The plan
# ---------------------------------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class ForecastPlan:
    """What pipeline.run_forecast and ml_context need. `year_t` is the last data year used; the forecast is for the
    next."""
    state: str
    spec: fc.Spec
    models: tuple[str, ...]
    pool: str
    basket: tuple[str, ...]
    county: str
    year_t: int


@dataclass
class Plan:
    """One run in one state: the configuration, every setting with its source, and what to know before approving it."""
    kind: str
    state: str
    config: si.IndexConfig | ForecastPlan | None = None
    rows: list[tuple[str, str, str]] = field(default_factory=list)       # (setting, value, source)
    notes: list[str] = field(default_factory=list)
    problems: list[str] = field(default_factory=list)

    @property
    def ready(self) -> bool:
        return self.config is not None and not self.problems


@dataclass
class Answer:
    """The planner's answer to a question: plans, or the reason there is none."""
    question: str
    reply: dict
    plans: list[Plan] = field(default_factory=list)
    declined: str = ""                          # a key of DECLINE
    problems: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def ready(self) -> bool:
        return bool(self.plans) and not self.problems and all(p.ready for p in self.plans)


def states_named(question: str) -> list[str]:
    """States the question names, by full name or capital two-letter code, in the app's order. "West Virginia" is not
    Virginia, and "Washington County" is not Washington.
    # R: names(state_names)[stringr::str_detect(question, state_names)]"""
    text, out = question, set()
    for code, name in sorted(STATE_NAMES.items(), key=lambda kv: -len(kv[1])):
        pat = rf"\b{name}\b(?!\s+(?:County|Parish))"
        if re.search(pat, text, re.I):
            out.add(code)
            text = re.sub(pat, " ", text, flags=re.I)
        elif re.search(rf"\b{code}\b", text):
            out.add(code)
    if re.search(r"\bD\.C\.|\bWashington,? DC\b", question):
        out = (out | {"DC"}) - ({"WA"} if not re.search(r"\bWashington\b(?!,? D\.?C)", question) else set())
    return [c for c in STATE_NAMES if c in out]


def _short(county: str) -> str:
    """'Milwaukee County' -> 'milwaukee'. 'City' stays: St. Louis City and St. Louis County are different places."""
    return re.sub(r"\s+(county|parish|borough|municipality|census area|planning region)$", "", county.strip().lower())


def _counties_in(question: str, state: str) -> bool:
    q = question.lower()
    return any(re.search(rf"\b{re.escape(_short(n))}\b", q) for n in data.county_names(state).values())


def match_county(name: str, state: str) -> list[str]:
    """FIPS codes a county name could mean in a state: one is a match, two or more are ambiguous ('Baltimore' is a
    county and a city)."""
    names, want = data.county_names(state), name.split(",")[0].strip().lower()
    exact = [f for f, n in names.items() if n.lower() == want]
    if exact:
        return exact
    return [f for f, n in names.items() if _short(n) in (_short(want), f"{_short(want)} city")]


def grounded(question: str, reply: dict) -> tuple[dict, list[str], list[str]]:
    """The reply without the settings the question does not support; a note for each one dropped; and a problem for each
    setting the question names that the reply lacks, which would otherwise run at its default."""
    out, notes, missed = {}, [], []
    years = set(re.findall(r"\b(?:19|20)\d\d\b", question))

    def says(pattern: str) -> bool:
        return re.search(pattern, question, re.I) is not None

    def ok(k: str, v) -> bool:
        if k.endswith("year"):
            return str(v) in years
        if k == "counties":
            return _short(v.split(",")[0]) in question.lower()
        if k == "regions_from" and not says(DRAW_REGIONS):
            return False
        return k not in NAMED or says(NAMED[k].get(v, "$^"))

    for k, v in reply.items():
        given = v if isinstance(v, list) else [] if v is None else [v]
        if k == "counties":                      # "Arizona" is the state unless the question says "Arizona County"
            given = [c for c in given if c.title() not in STATE_NAMES.values() or says(rf"\b{re.escape(c)} (county|parish)")]
        kept = [x for x in given if ok(k, x)]
        if kept:
            out[k] = kept if isinstance(v, list) else kept[0]
        lost = [x for x in given if x not in kept]
        if lost:
            notes.append(f"The model proposed {FIELD_LABEL.get(k, k).lower()} = {', '.join(map(str, lost))}, which your "
                         "question does not mention; ignored.")
    kind = out.get("action")
    if kind == "forecast":
        if "target" not in out and says(INFECTION["hiv_prevalence"]):
            out["target"] = "hiv_prevalence"     # cannot be forecast; _forecast_plan says so
        if says(OTHER_METHOD):
            out["models"] = [*(m for m in out.get("models", []) if m != "other"), "other"]
        if out.get("pool") == "state_ring" and "neighbours" in out and not says(r"predict(?:or|ing from)|covariate|\blags?\b"):
            del out["neighbours"]                # the counties are named as training data, not as predictors
    used = {str(v) for k, v in out.items() if k.endswith("year")}
    for y in sorted(years - used):
        if not (y == "2024" and "sti_2024" in out):
            notes.append(f"Your question mentions {y}, but no setting uses it.")
    relevant = {"index": INDEX_FIELDS, "forecast": FORECAST_FIELDS}.get(kind, {})
    for k, pattern in MUST.items():
        m = re.search(pattern, question, re.I)
        if m and k in relevant and k not in out and not (k == "neighbours" and "pool" in out):
            missed.append(f"Your question says \"{m.group(0)}\", but the model gave no setting for "
                          f"{FIELD_LABEL[k].lower()}. Say it another way, or leave it out.")
    return out, notes, missed


def build(question: str, reply: dict) -> Answer:
    """Turn the model's reply into checked plans, one per state. Deterministic: the same reply gives the same plans.
    # R: purrr::map(states, ~ modifyList(default_config(.x), stated_settings))"""
    s, notes, missed = grounded(question, reply)
    ans = Answer(question, reply, notes=notes, problems=missed)
    action = s.get("action")
    if action in DECLINE:
        ans.declined, ans.notes, ans.problems = action, [], []
        return ans
    if action not in ("index", "forecast"):
        ans.problems.append("The model did not say which analysis this is.")
        return ans
    named = states_named(question)
    states = [c for c in dict.fromkeys(s.get("states", [])) if c in STATE_NAMES]
    for c in list(states):
        if c not in named and not _counties_in(question, c):
            states.remove(c)
            ans.notes.append(f"The model proposed {STATE_NAMES[c]}, which your question does not name; ignored.")
    left_out = [STATE_NAMES[c] for c in named if c not in states]
    if left_out:
        ans.problems.append(f"Your question names {', '.join(left_out)}, but the model left it out. Ask about it again.")
    if not states and not left_out:
        ans.problems.append("Which state? Shiny-HIV runs one state at a time.")
    ans.plans = [(_index_plan if action == "index" else _forecast_plan)(st, s) for st in states]
    if len(states) > 1:
        ans.notes.append("Each state is a separate run with its own regions and base; no test compares the states.")
    return ans


def _row(plan: Plan, s: dict, key: str, text: str, source: str | None = None) -> None:
    plan.rows.append((FIELD_LABEL[key], text, source or (YOU if key in s else DEFAULT)))


def _index_plan(state: str, s: dict) -> Plan:
    """An STI Index run. Same defaults as the app (pipeline.default_index_config), not those of make_report.py, which
    excludes suppressed counts unless told otherwise."""
    p = Plan("index", state)
    base = s.get("base_year", DEFAULT_BASE_YEAR)
    if not BASE_YEARS[0] <= base <= BASE_YEARS[1]:
        p.problems.append(f"The base year must be from {BASE_YEARS[0]} to {BASE_YEARS[1]}, not {base}.")
    mode, inference = s.get("suppression", DEFAULT_MODE), s.get("inference", DEFAULT_INFERENCE)
    if inference != "CR2" and mode == "impute":
        p.problems.append(f"{inference} is not available with multiple imputation, "
                          f"{'which you asked for' if 'suppression' in s else 'the default'}. Use CR2, or say how else to "
                          "treat suppressed counts (for example, exclude them).")
    about_pop = "pop_source" in s or "pop_year" in s
    weighted = s.get("weighted", about_pop)
    if about_pop and not weighted:
        p.notes.append("The population source and year have no effect on an unweighted index.")
    source = s.get("pop_source", "atlas_total")
    d = data.population()
    years = sorted(int(y) for y in d.loc[(d["state"] == state) & (d["source"] == source), "year"].unique())
    want = s.get("pop_year", base)
    pop_year = min(years, key=lambda y: abs(y - want)) if years else None        # as the app's control does
    if "pop_year" in s and pop_year != want:
        p.problems.append(f"{POP_SOURCES[source]} has no {want} values for {STATE_NAMES[state]}.")
    kw = dict(base_year=base, weighted=weighted, pop_source=source, pop_year=pop_year, mode=mode, inference=inference,
              forecast_2024=s.get("sti_2024") != "none",
              sti_forecast=s["sti_2024"] if s.get("sti_2024") in STI_FORECAST_METHODS else DEFAULT_STI_FORECAST)
    metric = s.get("regions_from")
    try:
        if metric:
            pub = [y for y in rs.published_years(state, metric) if y >= BASE_YEARS[0]]
            if not pub:
                raise rs.SuggestError(f"{STATE_NAMES[state]} has no published {LABEL[metric]} rates to suggest regions from.")
            window = (s.get("regions_first_year", pub[0]), s.get("regions_last_year", pub[-1]))
            if not pub[0] <= window[0] <= window[1] <= pub[-1]:
                raise rs.SuggestError(f"Regions can be suggested from {LABEL[metric]} rates of {pub[0]} to {pub[-1]}, "
                                      f"not {window[0]} to {window[1]}.")
            cfg = pipeline.suggested_index_config(state, rs.RegionSource(metric, window), **kw)
        else:
            cfg = pipeline.default_index_config(state, **kw)
    except rs.SuggestError as exc:
        p.problems.append(str(exc))
        cfg = None
    _row(p, s, "base_year", str(base))
    _row(p, s, "weighted", "yes" if weighted else "no", None if "weighted" in s else IMPLIED if about_pop else DEFAULT)
    if weighted:
        _row(p, s, "pop_source", POP_SOURCES[source])
        _row(p, s, "pop_year", str(pop_year))
    _row(p, s, "suppression", SUPPRESSION_MODES[mode])
    _row(p, s, "inference", inference)
    _row(p, s, "sti_2024", STI_FORECAST_METHODS.get(s.get("sti_2024", DEFAULT_STI_FORECAST), "not forecast"))
    if cfg is None:
        return p
    regions = cfg.regions
    sizes = ", ".join(f"{r} {len(v)}" for r, v in regions.items())
    how = (f"suggested from {LABEL[metric]} rates, {cfg.region_source.years[0]}-{cfg.region_source.years[1]}" if metric
           else "preset" if state in data.default_regions() else "four geographic clusters")
    _row(p, s, "regions_from", f"{how} (counties: {sizes})")
    p.config = cfg
    pub = data.state_frame(state, "exclude")
    pub = pub[pub["disease"].isin(HIV_MEASURES) & pub["rate"].notna() & pub["fips"].isin([f for f, _ in cfg.assignment])]
    if pub.empty:
        p.problems.append(f"{STATE_NAMES[state]} has no published county HIV rates, so there is nothing to regress.")
    elif not (pub["year"] == base).any():
        p.problems.append(f"No county in {STATE_NAMES[state]}'s regions has a published HIV rate in {base}; its rates cover "
                          f"{pub['year'].min()} to {pub['year'].max()}.")
    small = [r for r, v in regions.items() if len(v) < SMALLEST_FOR_INTERVAL]
    if small:
        p.notes.append(f"No interval can be given for {', '.join(small)}: fewer than {SMALLEST_FOR_INTERVAL} counties.")
    p.notes += [n for n in (rs.exploratory_note(cfg), rs.hiv_note(cfg)) if n]
    p.notes.append(f"The run estimates {len(HIV_MEASURES) * len(STIS) * len(regions)} slopes ({len(HIV_MEASURES)} HIV "
                   f"measures × {len(STIS)} STIs × {len(regions)} regions). Report all of them, not only the one you "
                   "asked about.")
    return p


def _forecast_plan(state: str, s: dict) -> Plan:
    """A county forecast run with the Forecasts tab's defaults; suppressed counts are left out there (D-44)."""
    p = Plan("forecast", state)
    target = s.get("target")
    if target is None:
        p.problems.append(f"Which infection? Shiny-HIV forecasts {', '.join(LABEL[t] for t in FORECAST_TARGETS)}.")
        return p
    if target not in FORECAST_TARGETS:
        p.problems.append(f"{LABEL[target]} cannot be forecast; choose from "
                          f"{', '.join(LABEL[t] for t in FORECAST_TARGETS)}.")
        return p
    models = tuple(m for m in MODELS if m in s.get("models", ["Ridge"]))
    if "other" in s.get("models", []):
        p.problems.append(f"Shiny-HIV fits {', '.join(MODELS)}; the other method you named is not available.")
    asked = s.get("covariates")
    covariates = tuple(c for c in FORECAST_TARGETS if c != target and (asked is None or c in asked))
    if asked and target in asked:
        p.notes.append(f"{LABEL[target]} is the target: its own past years are always used, so it is not a covariate.")
    neighbours = tuple(v for k, v in NEIGHBOURS.items() if k in s.get("neighbours", []))
    if "neighbour_type" in s and not neighbours and s.get("pool") != "state_ring":
        p.notes.append("The type of neighbour has no effect without neighbour lags or out-of-state training counties.")
    interactions = tuple(i for i in fc.INTERACTION_LABELS if i in s.get("interactions", []))
    spec = fc.Spec(target=target, covariates=covariates, interactions=interactions, spatial=neighbours,
                   weights=s.get("neighbour_type", "queen"))
    counties = []
    for name in s.get("counties", []):
        hit = match_county(name, state)
        if len(hit) == 1:
            counties.append(hit[0])
        elif hit:
            both = " or ".join(data.county_names(state)[f] for f in hit)
            p.problems.append(f"\"{name}\" could be {both}. Say which.")
        else:
            p.problems.append(f"{STATE_NAMES[state]} has no county called \"{name}\".")
    pool = s.get("pool", "state")
    if pool == "basket" and not counties:
        p.problems.append("To train on selected counties only, name the counties.")
    train = fc.pool_counties(state, pool, tuple(counties), spec)
    if len(train) < 2 and not p.problems:
        p.problems.append(f"The training pool has fewer than two counties with {LABEL[target]} data.")
    from .tabs.forecast_tab import largest                   # pure function; no Shiny session needed
    basket = tuple(f for f in (counties or largest(state, FORECAST_COUNTIES)) if f in set(train))
    lost = [data.county_names(state)[f] for f in counties if f not in set(train)]
    if lost and len(train) >= 2:
        p.problems.append(f"No {LABEL[target]} rates for {', '.join(lost)}.")
    d = data.analysis_frame(spec.mode)
    have = d.loc[(d["disease"] == target) & d["fips"].isin(train) & d["rate_used"].notna(), "year"]
    if have.empty:
        return p
    last, earliest = int(have.max()), int(have.min()) + spec.lags + MIN_TRAIN_YEARS       # as fc.run_backtest
    year = s.get("forecast_year", last)
    if earliest > last + 1:
        p.problems.append(f"Too few years of {LABEL[target]} data in {STATE_NAMES[state]} to forecast: they start in "
                          f"{int(have.min())}, and the first forecast needs {spec.lags + MIN_TRAIN_YEARS} earlier years.")
    elif not earliest <= year <= last + 1:
        p.problems.append(f"{LABEL[target]} in {STATE_NAMES[state]} can be forecast for {earliest} to {last + 1}, "
                          f"not {year}.")
    names = data.county_names(state)
    _row(p, s, "target", LABEL[target])
    _row(p, s, "forecast_year", f"{year} (data through {year - 1})")
    _row(p, s, "models", ", ".join(models) or "none available")
    _row(p, s, "covariates", ", ".join(LABEL[c] for c in covariates) or "none")
    _row(p, s, "interactions", ", ".join(fc.INTERACTION_LABELS[i] for i in interactions) or "none")
    _row(p, s, "neighbours", " and ".join({"own": f"their {LABEL[target]} rates", "cov": "their covariates"}[n]
                                          for n in neighbours) or "none")
    if neighbours or pool == "state_ring":
        _row(p, s, "neighbour_type", WEIGHT_TYPES[spec.weights])
    _row(p, s, "pool", POOLS[pool])
    _row(p, s, "counties", ", ".join(names[f] for f in basket) or "none")
    p.rows.append(("Suppressed counts", SUPPRESSION_MODES["exclude"], DEFAULT))
    if basket and models and not p.problems:
        p.config = ForecastPlan(state, spec, models, pool, basket, basket[0], year - 1)
    return p


# ---------------------------------------------------------------------------------------------------------------------
# Showing it
# ---------------------------------------------------------------------------------------------------------------------
def command(plan: Plan) -> str:
    """The make_report.py command that runs exactly this plan. Every setting is written out, because that script's own
    default for suppressed counts (exclude) is not the app's (impute)."""
    c = plan.config
    a = ["uv", "run", "python", "scripts/make_report.py", plan.kind, "--state", plan.state]
    if plan.kind == "index":
        a += ["--mode", c.mode, "--base-year", c.base_year, "--pop-source", c.pop_source, "--pop-year", c.pop_year_used,
              "--inference", c.inference.lower(), "--sti-forecast", c.sti_forecast]
        a += ["--weighted"] if c.weighted else []
        a += [] if c.forecast_2024 else ["--no-forecast-2024"]
        if c.region_source is not None:
            a += ["--suggest", c.region_source.metric, "--suggest-window", *c.region_source.years]
    else:
        sp = c.spec
        a += ["--mode", sp.mode, "--target", sp.target, "--models", *c.models, "--covariates", *sp.covariates,
              "--weights", sp.weights, "--pool", c.pool, "--basket", *c.basket, "--county", c.county, "--year", c.year_t]
        a += ["--interactions", *sp.interactions] if sp.interactions else []
        a += ["--spatial", *sp.spatial] if sp.spatial else []
    return shlex.join(str(x) for x in a)


def describe(ans: Answer) -> str:
    """The answer as plain text for the terminal."""
    if ans.declined:
        return f"No plan. {DECLINE[ans.declined]}"
    out = []
    for p in ans.plans:
        out += [f"{'STI Index' if p.kind == 'index' else 'Forecast'}: {STATE_NAMES[p.state]}", ""]
        w = max((len(r[1]) for r in p.rows), default=0)
        out += [f"  {a:<23} {b:<{min(w, 70)}}  [{c}]" for a, b, c in p.rows]
        out += [f"  Note: {n}" for n in p.notes] + [f"  PROBLEM: {n}" for n in p.problems]
        if p.ready and not ans.problems:
            out += ["", "  To run it:", f"  {command(p)}"]
        out.append("")
    out += [f"Note: {n}" for n in ans.notes] + [f"PROBLEM: {n}" for n in ans.problems]
    out.append("Nothing has been run. Check the settings, then run the command above." if ans.ready
               else "Not ready to run: settle the problems above and ask again.")
    return "\n".join(out)
