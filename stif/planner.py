"""Planner: a question in plain English -> Shiny-HIV settings, checked, for a person to approve (D-88); or, when the
question is about the published numbers themselves, a DuckDB query that is run at once (D-89, stif/query.py).

A local language model (Ollama) does one thing here: it says which settings the question states. Everything else is
code. ask() gets the model's reply, held to a fixed shape; build() turns it into the configuration objects the app uses.

    - A setting the question does not state keeps the app's default, and every setting is shown with where it came from.
    - Small models fill in settings nobody asked for (Qwen 3.5 gave a base year of 2010 to a question with no year in
      it). So a year, state or county must appear in the question, and every other value needs its own words there
      (NAMED); a value that fails is dropped and the plan says so. Words with no setting to match them stop the plan
      (MUST).
    - A setting the app cannot honour is a problem, never a silent change; a plan with problems is not ready to run.
    - A query is a choice among fixed options, never SQL from the model. Years, limits, the measure and the direction are
      read from the question's words by code; the model settles what the words leave open. A condition the data cannot
      honour stops the query (NOT_HELD), and so does a number in the question that nothing uses.
    - When the question asks to see particular figures or a map of a run, figures_named() says which, and
      scripts/plan_analysis.py offers to build the report and read them out of it (D-90, stif/extract.py).
Nothing here fits a model or runs an analysis. Nothing in the app imports this file, and the question never leaves this
computer: _post() talks only to Ollama on localhost.

# R: reply <- ellmer::chat_ollama(model = "qwen3.5")$chat_structured(question, type = settings_type)
"""
from __future__ import annotations

import functools
import json
import re
import shlex
import urllib.error
import urllib.request
from dataclasses import dataclass, field

from . import data, extract, pipeline, query
from . import forecast as fc
from . import region_suggest as rs
from . import sti_index as si
from .config import (DEFAULT_BASE_YEAR, DEFAULT_INFERENCE, DEFAULT_MODE, DEFAULT_STI_FORECAST, FORECAST_TARGETS,
                     HIV_MEASURES, LABEL, MIN_TRAIN_YEARS, MODELS, POOLS, POP_SOURCES, STATE_NAMES,
                     STATUSES, STI_FORECAST_METHODS, STIS, SUPPRESSION_MODES, WEIGHT_TYPES)

OLLAMA = "http://localhost:11434"
DEFAULT_MODEL = "qwen3.5"
MAP_YEARS = (2008, 2024)                 # years with an index; 2024 STI values are forecasts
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
                  "gonorrhea and P&S syphilis: the published rates and counts, a regional index with regressions, and "
                  "one-year-ahead forecasts.",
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

LOOKUP_FIELDS = {
    "counties": {"type": "array", "items": {"type": "string"}},
    "level": _one("county", "state"),
    "value": _one("rate", "cases"),
    "order": _one("highest", "lowest"),
    "top": {"type": "integer"},
    "count_counties": {"type": "boolean"},
    "status": _one(*STATUSES),
}


def _shape(fields: dict) -> dict:
    """Every field is required; one the question does not state is null, or [] for a list. (With optional fields the
    model could not return to one it had passed, because Ollama holds the reply to the order of the shape. "anyOf"
    would be the other way to allow null, but it made Ollama 0.40.26 stall.)"""
    def nullable(v: dict) -> dict:
        return {**v, "type": [v["type"], "null"], **({"enum": [*v["enum"], None]} if "enum" in v else {})}
    f = {k: v if k == "action" or v["type"] == "array" else nullable(v) for k, v in fields.items()}
    return {"type": "object", "properties": f, "required": list(f)}


KIND_SCHEMA = _shape({"action": _one("lookup", "index", "forecast", *DECLINE), "states": _many(*STATE_NAMES)})
SETTINGS_SCHEMA = {"index": _shape(INDEX_FIELDS), "forecast": _shape(FORECAST_FIELDS), "lookup": _shape(LOOKUP_FIELDS)}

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
    "sti_2024": {"ml": ANY, "ols": r"2024.*(?:\bols\b|least squares)|(?:\bols\b|least squares).*2024",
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
MAP = r"\b(?:maps?|mapped|mapping|choro?pleths?|chloropleths?)\b"
REGRESSION = r"\b(?:coefficients?|slopes?|betas?|confidence intervals?|regressions?|ols)\b"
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
    "map_years": "Years mapped", "base_year": "Index base year", "weighted": "Population-weighted", "pop_source": "Population source",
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
  lookup            the published numbers themselves: which counties or states are highest or lowest, a ranking, the rate
                    or number of cases in a place, how it changed over past years, how many counties are suppressed
  index             associations, trends or regressions between a regional STI index and HIV; also any request that sets a
                    base year, population weights, regions, suppressed or imputed counts, the bootstrap or placebo test
  forecast          predicting the rate of HIV, chlamydia, gonorrhea or syphilis in counties, by any method
or, when the request cannot be done:
  causal            asks whether one thing causes another, or for the effect of a policy
  shop_for_result   asks to try or pick settings until the result is significant, or for the settings that make it so
  not_in_app        needs data the app lacks (race, age, sex, income, other countries, or a disease that is not HIV,
                    chlamydia, gonorrhea or syphilis)
states lists the two-letter code of every state the question names, [] if it names none.

"Which Utah counties had the most gonorrhea in 2015?" -> {"action":"lookup","states":["UT"]}
"How has syphilis changed in Ada County, Idaho since 2012?" -> {"action":"lookup","states":["ID"]}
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
    if kind == "lookup":
        return head + """
counties             county names in the question, as written; the state is not a county
level                county if the answer is about counties, state if it is about whole states
value                rate, or cases for the number of cases
order                highest or lowest first
top                  how many places to list, only if the question gives a number
count_counties       true only if the question asks how many counties there are of some kind
status               suppressed, zero, positive or not_available, only if the question asks for counties of that kind

"Which three Utah counties had the most gonorrhea cases in 2015?" -> level "county", value "cases", order "highest",
top 3, everything else null or [].
"What was the syphilis rate in Polk County, Iowa?" -> counties ["Polk"], level "county", value "rate", everything else
null or []."""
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
        others = _one("lookup", "index", "forecast", *(k for k in DECLINE if k != "shop_for_result"))
        shape = {**KIND_SCHEMA, "properties": {**KIND_SCHEMA["properties"], "action": others}}
        out = _chat(kind_prompt(), question, shape, model, timeout)
    if out.get("action") in ("lookup", "not_in_app") and re.search(f"{MAP}|{REGRESSION}", question, re.I):
        out["action"] = "index"                  # maps and slopes are the index report's (D-90)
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
    settings: dict = field(default_factory=dict)         # what the question stated, as given to the builder
    figures: extract.Target | None = None                # the figures of the run the question asks to see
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
    queries: list[query.Query] = field(default_factory=list)

    @property
    def ready(self) -> bool:
        return bool(self.plans or self.queries) and not self.problems and all(p.ready for p in self.plans)

    @property
    def runs(self) -> list[list[Plan]]:
        """The plans by state. A state has more than one only when maps of several years are asked for (D-91)."""
        return [[p for p in self.plans if p.state == st] for st in dict.fromkeys(p.state for p in self.plans)]


_ANY_STATE = "|".join(sorted(STATE_NAMES.values(), key=len, reverse=True))


def _state_pattern(name: str) -> str:
    """A state's name in a question. "Washington County" and "Kansas City" are not the states, but "every Colorado
    county" and "Louisiana parishes" are about the state."""
    return (rf"\b(?:(?<=\bevery )|(?<=\beach )|(?<=\bany )|(?<=\bwhich )|(?<=\bwhat )|(?<=\bone )|(?<=\bper )){name}"
            rf"(?=\s+(?:county|parish)\b(?!,? (?:in )?(?:{_ANY_STATE})\b))|\b{name}\b(?!\s+(?:county|parish|city)\b)")


def states_named(question: str) -> list[str]:
    """States the question names, by full name or capital two-letter code, in the app's order. "West Virginia" is not
    Virginia, and "Washington County" is not Washington.
    # R: names(state_names)[stringr::str_detect(question, state_names)]"""
    text, out = question, set()
    for code, name in sorted(STATE_NAMES.items(), key=lambda kv: -len(kv[1])):
        pat = _state_pattern(name)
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
    if action == "lookup":
        ans.notes, ans.problems = [], []         # they speak of settings; _lookup reads the question itself
        _lookup(ans, s)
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
    each = [s]
    if action == "index" and re.search(MAP, question, re.I):
        years, fixed = map_years(question, s)
        if years or fixed:
            each = [{**s, **m} for m in map_settings(years or [fixed], fixed)]
            ans.notes = [n for n in ans.notes if not re.search(r"mentions (?:19|20)\d\d, but", n)]
            if len(years) == 1 and not fixed:
                ans.notes.append(f"The report maps the index base year, so {years[0]} is the base year of this run.")
    ans.plans = [make_plan(action, st, one, question) for st in states for one in each]
    if len(states) > 1:
        ans.notes.append("Each state is a separate run with its own regions and base; no test compares the states.")
    return ans


def map_years(question: str, s: dict) -> tuple[list[int], int | None]:
    """The years a map question asks for, and the base year if it sets one apart ("base year 2010", "relative to 2010").
    Years given for the population or for drawing regions are not map years."""
    m = re.search(rf"\b(?:(?:base|reference) year|relative to|indexed to|base)(?: of| is| =|:|=)?\s*{_YEAR}\b"
                  rf"(?!\s*(?:,|and|or|to|through|-|–)\s*(?:and )?(?:19|20)\d\d)|"
                  rf"\b{_YEAR} (?:as (?:the |a )?)?(?:single )?(?:base|reference)(?: year)?\b", question, re.I)
    fixed = int(m.group(1) or m.group(2)) if m else None
    text = question[:m.start()] + " " + question[m.end():] if m else question
    used = {s[k] for k in ("pop_year", "regions_first_year", "regions_last_year") if k in s}
    years = years_named(text, *MAP_YEARS)[0] if not used else sorted(
        {int(y) for y in re.findall(rf"\b{_YEAR}\b", text)} - used)
    return years, fixed


def map_settings(years: list[int], base: int | None) -> list[dict]:
    """The runs that map `years`: one run with one base year, or with base=None one run per year, each its own base (D-91).
    # R: if (is.null(base)) lapply(years, \\(y) list(base_year = y)) else list(list(base_year = base, map_years = years))"""
    if base is None:
        return [{"base_year": y, "map_years": None} for y in years]
    return [{"base_year": base, "map_years": None if years == [base] else list(years)}]


def make_plan(kind: str, state: str, settings: dict, question: str) -> Plan:
    """One state's plan from checked settings, with the figures the question asks to see."""
    settings = {k: v for k, v in settings.items() if v is not None}
    plan = (_index_plan if kind == "index" else _forecast_plan)(state, settings)
    plan.settings = settings
    figures_named(question, plan)
    return plan


# ---------------------------------------------------------------------------------------------------------------------
# Figures of a run (D-90): which the question asks to see, and changing a plan by hand
# ---------------------------------------------------------------------------------------------------------------------
SLOPE = (r"\bcoefficients?\b|\bslopes?\b|\bbetas?\b|\bp-?values?\b|\bintervals?\b|\bestimates?\b|\bols\b|"
         r"\bhow (?:strong|large|big|much)|\bpartial r|\br-?squared|\bR²")
BASE_RATE = r"\bbase[- ](?:year )?(?:rates?|means?)\b|\b(?:mean|average) (?:[\w&-]+ ){0,3}rates?\b"
ORDINAL = dict(zip("one two three four five six seven eight nine ten".split(), range(1, 11)))


def regions_named(question: str, cfg: si.IndexConfig) -> list[str]:
    """Regions a question names: "Region 2", "regions 1 and 3", "R4", or a region's own name. "Partial R2" is not one.
    # R: stringr::str_extract_all(question, "R\\d")"""
    num = r"(?:R?\d{1,2}(?!\d)|" + "|".join(ORDINAL) + r")"
    out = []
    for m in re.finditer(rf"\bregions?\s+({num}(?:\s*(?:,|and|&|or|,\s*and)\s*{num})*)\b", question, re.I):
        out += [f"R{ORDINAL.get(w.lower(), w.upper().lstrip('R'))}" for w in re.findall(num, m.group(1), re.I)]
    out += re.findall(r"(?<!partial )(?<!within )(?<!adjusted )\bR\d+\b", question)
    out += [r for r, name in cfg.names.items() if name and re.search(rf"\b{re.escape(name)}\b", question)]
    return list(dict.fromkeys(out))


def figures_named(question: str, plan: Plan) -> None:
    """Set plan.figures when the question asks to see a number or a map of the run. The words decide, not the model.
    A forecast counts when the question names a county: the report's comparison table is about one county."""
    def says(pattern: str) -> bool:
        return re.search(pattern, question, re.I) is not None

    if plan.kind == "forecast":
        if says(MAP):
            plan.problems.append("The forecast report has no map of forecasts.")
        elif plan.config is not None and plan.settings.get("counties"):
            plan.figures = extract.Target("forecast")
            if len(plan.config.basket) > 1:
                plan.notes.append(f"The report's table of forecasts covers one county, "
                                  f"{data.county_names(plan.state)[plan.config.county]}; the others are in its first figure.")
        return
    if plan.config is None:
        return
    regions = regions_named(question, plan.config)
    lost = [r for r in regions if r not in plan.config.regions]
    if lost:
        plan.problems.append(f"{STATE_NAMES[plan.state]} has regions {', '.join(plan.config.regions)} in this plan, not "
                             f"{', '.join(lost)}.")
        return
    get = "map" if says(MAP) else "base_rate" if says(BASE_RATE) else "slope" if says(SLOPE) or regions else None
    if get is None:
        return
    hiv = tuple(m for m, p in (("hiv_diagnoses", r"diagnos"), ("hiv_prevalence", r"prevalence")) if says(p))
    stis = tuple(m for m in STIS if says(INFECTION[m]))
    if get == "map":
        regions = []
        plan.notes = [n for n in plan.notes if not n.startswith("The run estimates")]
        plan.notes.append("The report's map shows each county's index (its rate over its region's base-year mean), shaded "
                          "within each region; it is not a map of the rates themselves.")
        _check_map_years(plan, hiv, stis)
    if get == "slope" and says(r"\bp-?values?\b"):
        plan.notes.append("The report gives each slope with its 95% interval, not a p-value.")
    plan.figures = extract.Target(get, tuple(regions), hiv, stis)


def _check_map_years(plan: Plan, hiv: tuple, stis: tuple) -> None:
    """Years mapped from one run need a value to map; the base year has been checked already."""
    years = plan.settings.get("map_years", [])
    shown = [*(hiv or (() if stis else HIV_MEASURES)), *(stis or (() if hiv else STIS))]
    d = data.state_frame(plan.state, "exclude")
    have = set(d.loc[d["disease"].isin(shown) & d["rate"].notna(), "year"])
    if 2024 in years and any(m in STIS for m in shown):
        if plan.config.forecast_2024:
            plan.notes.append("STI maps of 2024 show forecasts, not published figures.")
            have.add(2024)
        else:
            plan.problems.append("There are no 2024 STI values to map without the 2024 forecast.")
    gone = [y for y in years if not MAP_YEARS[0] <= y <= MAP_YEARS[1] or y not in have]
    if gone:
        plan.problems.append(f"There is nothing to map in {', '.join(map(str, gone))}; the index covers {MAP_YEARS[0]} to "
                             f"{MAP_YEARS[1]}, where rates are published.")


CHOICES = {"index": INDEX_FIELDS, "forecast": FORECAST_FIELDS}
CHOICE_LABEL = {
    "pop_source": POP_SOURCES, "suppression": SUPPRESSION_MODES, "sti_2024": {**STI_FORECAST_METHODS, "none": "not forecast"},
    "regions_from": LABEL, "target": LABEL, "covariates": LABEL, "interactions": fc.INTERACTION_LABELS,
    "neighbours": {"same_infection": "their rates of the infection forecast", "other_infections": "their covariates"},
    "neighbour_type": WEIGHT_TYPES, "pool": POOLS,
    "inference": {"CR2": "cluster-robust", "WCB": "wild cluster bootstrap", "placebo": "let the placebo test choose"},
}


def choices(kind: str, key: str) -> list[str]:
    """The values a setting can take, or [] when it is a year, yes/no or a list of counties."""
    f = CHOICES[kind][key]
    found = f.get("enum") or f.get("items", {}).get("enum") or []
    return [v for v in found if v != "other" and (key, v) != ("target", "hiv_prevalence")]


def read_choice(kind: str, key: str, text: str):
    """The value typed for a setting: a number from the list shown, or the value itself. ValueError says what is wrong."""
    f, text = CHOICES[kind][key], text.strip()
    if f["type"] == "integer":
        if not re.fullmatch(r"(?:19|20)\d\d", text):
            raise ValueError("Give a four-digit year.")
        return int(text)
    if f["type"] == "boolean":
        if text.lower() not in ("y", "yes", "n", "no"):
            raise ValueError("Answer yes or no.")
        return text.lower().startswith("y")
    many, options = f["type"] == "array", choices(kind, key)
    if not options:
        return [w.strip() for w in text.split(",") if w.strip()]
    if many and text.lower() == "none":
        return ["none"] if "none" in options else []
    out = []
    for w in text.split(",") if many else [text]:
        w = w.strip()
        hit = [options[int(w) - 1]] if w.isdigit() and 1 <= int(w) <= len(options) else [
            o for o in options if w.lower() in (o.lower(), str(CHOICE_LABEL.get(key, {}).get(o, "")).lower())]
        if not hit:
            raise ValueError(f"\"{w}\" is not one of the choices.")
        out += hit
    return list(dict.fromkeys(out)) if many else out[0]


def change(plan: Plan, new: dict, question: str, typed: set | None = None) -> Plan:
    """The plan again with settings changed by hand; None puts a setting back to its default. Every check runs again.
    `typed` names the settings to mark as changed, when `new` holds others too."""
    s = {k: v for k, v in {**plan.settings, **new}.items() if v is not None}
    out = make_plan(plan.kind, plan.state, s, question)
    mine = {FIELD_LABEL[k] for k, v in new.items() if v is not None and (typed is None or k in typed)}
    out.rows = [(a, b, "your change" if a in mine else c) for a, b, c in out.rows]
    return out


# ---------------------------------------------------------------------------------------------------------------------
# Questions about the published numbers (D-89): the question's own words settle a setting where they can
# ---------------------------------------------------------------------------------------------------------------------
NOT_HELD = {                                 # conditions no query can honour; dropping one would answer another question
    r"(?:people|persons|residents|those|anyone|patients) (?:aged? )?(?:over|under|above|below|between|\d+)(?: \d+)?|"
    r"\b\d+[- ]year[- ]olds?|\b\d+ (?:and|or) (?:older|over|up|under|younger)|\b(?:over|under)[- ]\d+s\b|"
    r"\b(?:black|white|hispanic|latin[aox]s?|asian|native american|african american|rac(?:e|ial)|ethnic\w*|m[ea]n|"
    r"wom[ea]n|(?:fe)?males?|gender|sex(?:es)?|youth|teen\w*|young\w*|old(?:er)?|elderly|infants?|babies|age(?:s|d)?"
    r"(?! 13)|adults?|adolescents?|msm|gay|heterosexual\w*|transgender|drug|inject\w*|transmission)\b":
        "The county data are not broken down by {}.",
    r"\b(?:incomes?|poverty|uninsured|insurance|education|unemploy\w*|deaths?|died|mortality|prep|viral\w*|treatment|"
    r"linkage|tests?|testing|tested|late diagnos\w*|congenital|stage 3|homeless\w*|clinics?|vaccin\w*)\b":
        "Shiny-HIV has no data on {}.",
    r"\b(?:months?|monthly|quarter(?:s|ly)?|weeks?|weekly|days?|daily|january|february|march|april|june|july|august|"
    r"september|october|november|december)\b": "The data are yearly, so there is nothing for {}.",
    r"\b(?:zip|zip ?codes?|tracts?|neighbou?rhoods?|cit(?:y|ies)|towns?|metro\w*|msas?|suburb\w*|"
    r"regions?|regional|midwest\w*|north(?:ern|east\w*|west\w*)?|south(?:ern|east\w*|west\w*)?|eastern|western|"
    r"coast\w*|border\w*|neighbou?r\w*|adjacent|surrounding|near(?:by|est)?|around)\b":
        "A query covers named counties, whole states or the country; it cannot select by {}.",
    r"\b(?:except|exclud\w*|other than|outside|besides|apart from|not counting|leaving out|without)\b":
        "A query cannot leave places out (\"{}\").",
    r"\b(?:medians?|percentiles?|quartiles?|quintiles?|deciles?|standard deviations?|variances?|correlat\w*|ratios?|"
    r"times (?:as|the|higher|more)|twice|double[ds]?|tripled?|halve[ds]?|half|than (?:the )?(?:state|national|average|"
    r"mean|us|u\.s\.)|(?:above|below) (?:the )?(?:average|mean|state|national))\b":
        "A query ranks, lists, counts and compares years; it does not work out \"{}\".",
    r"\b(?:ago|pandemic|covid\S*|decades?|recent years|(?:19|20)?\d0s)\b": "Give the years as numbers, not \"{}\".",
    r"\b(?:populations? of|populous|populations?$|most people|least people|fewest people|population size|how many people live)\b":
        "Queries cover infections, not {}.",
}
# Any other word right before "counties" or "states" picks some of them out ("wealthy counties"), unless it is one of these.
BEFORE_PLACES = (r"which|what|the|a|all|any|every|each|these|those|of|in|by|for|from|to|on|at|and|or|among|amongst|across|"
                 r"between|with|how|many|more|most|fewest|two|other|do|does|did|had|have|has|is|are|were|was|will|can|"
                 r"where|when|if|that|than|then|me|my|our|us|u\.?s\.?|united|american|rank\w*|list|show|compare|order|sort|"
                 r"plot|name|find|give|county|parish|counties|cases?|rates?|counts?|diagnos\w+|prevalence|infections?|data|"
                 r"hiv|st[id]s?|chlam\w*|gonor\w*|syph\w*|top|bottom|first|last|second|third|number|suppressed|withheld|"
                 r"zero|published|missing|high\w*|low\w*|worst|best|larg\w+|small(?:est)|bigg\w+|great\w+|lead\w+|hardest|"
                 r"hit|fast\w+|growing|rising|falling|declining|non-?zero|\d+|" + "|".join(
                     "one two three four five six seven eight nine ten eleven twelve fifteen twenty".split()))
HIGH = r"\bhigh|\bmost\b|\btop\b|\blargest|\bbiggest|\bgreatest|\bworst|\bmaximum|\bleading|\bhardest|\bfastest"
LOW = r"\blow|\bleast\b|\bfewest|\bbottom\b|\bsmallest|\bbest\b|\bminimum"
UP = r"\bincreas|\bris(?:e|es|en|ing)\b|\brose\b|\bgr[eo]w|\bjump|\bworsen|\bsurg|\bgain|\bg(?:o|oes|oing|one) up|\bwent up"
DOWN = r"\bdecreas|\bf[ae]ll|\bdeclin|\bdrop|\breduc|\bimprov|\bshr[aiu]nk|\bg(?:o|oes|oing|one) down|\bwent down"
CHANGED = rf"\bchang|{UP}|{DOWN}"
OVER_TIME = (r"over time|over the years|\btrend|\bhistory\b|\b(?:each|every|by|per|all|which|what) years?\b|"
             r"year[- ](?:by|over)[- ]year|\bannual|^when\b")
CASES = r"\bcases\b|\b(?:most|fewest|more|fewer) (?:new |hiv )*(?:diagnoses|infections)|\bcounts?\b|\bhow many (?:people|persons|new|diagnos|infections)|\bnumbers? of (?!count|parish)"
NATIONAL = r"\bnation|\bcountry\b|\bunited states\b|\bU\.?S\.?A?\b|\bamerica"
STATUS_WORDS = {"suppressed": r"suppress|withh[eo]ld|hidden|masked", "zero": r"\bzero\b|\b(?:no|0|any) ",
                "not_available": r"missing|not available|unavailable|no data|not report", "positive": r"publish|report"}
NUMBERS = {w: i for i, w in enumerate(("one two three four five six seven eight nine ten eleven twelve thirteen "
                                       "fourteen fifteen sixteen seventeen eighteen nineteen twenty").split(), 1)}
_YEAR = r"((?:19|20)\d\d)"
_NUM = r"(\d[\d,]*(?:\.\d+)?|" + "|".join(NUMBERS) + r")\b"
_PLACE_WORD = r"(?:county|parish|borough|census area|municipality|planning region)"


def _number(text: str) -> float:
    return float(NUMBERS.get(text.lower()) or text.replace(",", ""))


def measures_named(text: str) -> list[str]:
    """The measures a question is about. "HIV" alone is new diagnoses; "living with HIV" is prevalence; "STIs" is all
    three.
    # R: names(patterns)[stringr::str_detect(text, patterns)]"""
    t, out = text.lower(), []
    prevalence = re.search(r"prevalen|living with|\bplwh|people with (?:diagnosed )?hiv", t)
    hiv = re.search(r"\bhiv\b", t)
    if hiv and (not prevalence or re.search(r"diagnoses|diagnosis|new(?:ly)? |\bhiv\b(?! prevalen).*\band\b.*prevalen", t)):
        out.append("hiv_diagnoses")
    if prevalence:
        out.append("hiv_prevalence")
    every = re.search(r"\bst[id]s?\b|sexually transmitted", t)
    named = [m for m, p in (("chlamydia", "chlam"), ("gonorrhea", "gonor"), ("syphilis", "syph")) if p in t]
    return out + (named or (list(STIS) if every else []))


def years_named(text: str, first: int, last: int) -> tuple[list[int], bool, str]:
    """The years in a question, whether they are a period (every year between them), and the text without them. `first`
    and `last` are the published years, for "since 2015" and "the last five years"."""
    def cut(m) -> str:
        return text[:m.start()] + " " + text[m.end():]

    m = re.search(rf"(?:from |between )?{_YEAR}\s*(?:-|–|—|to|through|thru|until|till|and)\s*{_YEAR}", text, re.I)
    if m and (not re.search(r"\band\b", m.group(0), re.I) or m.group(0).lower().startswith(("between", "from"))):
        a, b = sorted(map(int, m.groups()))
        return list(range(a, b + 1)), True, cut(m)
    m = re.search(rf"\b(since|after|before|until|through|up to|starting in|from) {_YEAR}(?: on(?:wards?)?)?", text, re.I)
    if m:
        word, y = m.group(1).lower(), int(m.group(2))
        a, b = {"after": (y + 1, last), "before": (first, y - 1)}.get(
            word, (y, last) if word in ("since", "starting in", "from") else (first, y))
        return list(range(a, b + 1)) or [y], True, cut(m)
    m = re.search(rf"\b(?:last|past|previous|recent|latest) {_NUM} years", text, re.I)
    if m:
        return list(range(last - int(_number(m.group(1))) + 1, last + 1)), True, cut(m)
    years = sorted({int(y) for y in re.findall(rf"\b{_YEAR}\b", text)})
    if years:
        return years, False, re.sub(rf"\b{_YEAR}\b", " ", text)
    m = re.search(r"\b(?:(?:in|for|during) )?(?:the )?(?:most recent|latest|last|current|this) (?:available )?(?:year|data)\b|"
                  r"\bmost recent(?:ly)?\b|\blatest\b", text, re.I)
    return [], False, cut(m) if m else text


def limits_named(text: str) -> tuple[list[tuple[str | None, str, float, str]], str]:
    """Conditions such as "at least 20 cases" or "10 or more", and the text without them. Each is (rate, cases or None
    when the question does not say; the comparison; the number; the words)."""
    words = {">=": r"at least|no (?:less|fewer|lower) than|minimum of|≥", "<=": r"at most|no (?:more|higher) than|up to|≤",
             ">": r"more than|greater than|higher than|larger than|above|over|exceed(?:s|ed|ing)?|>",
             "<": r"less than|fewer than|lower than|smaller than|below|under|<"}
    tail = r"(\s*(?:%|percent))?(\s*per (?:100,?000|100k)(?: people| population)?)?(\s*(?:new |reported |hiv |chlamydia |" \
           r"gonorrhea |syphilis )*(?:cases|diagnoses|infections|people))?"
    out = []
    if m := re.search(rf"\bbetween {_NUM} and {_NUM}{tail}", text, re.I):
        on = "percent" if m.group(3) else "rate" if m.group(4) else "cases" if m.group(5) else None
        out = [(on, op, _number(x), m.group(0).strip()) for op, x in ((">=", m.group(1)), ("<=", m.group(2)))]
        text = text[:m.start()] + " " + text[m.end():]
    patterns = [(op, rf"(?:{w})\s*(?:a rate of )?{_NUM}{tail}") for op, w in words.items()]
    patterns += [(">=", rf"\b{_NUM}{tail} or (?:more|higher|greater|above)\b(\s+(?:cases|diagnoses))?"),
                 ("<=", rf"\b{_NUM}{tail} or (?:fewer|less|lower|below)\b(\s+(?:cases|diagnoses))?")]
    for op, pat in patterns:
        while m := re.search(pat, text, re.I):
            on = "percent" if m.group(2) else "rate" if m.group(3) else "cases" if any(m.groups()[3:]) else None
            out.append((on, op, _number(m.group(1)), m.group(0).strip()))
            text = text[:m.start()] + " " + text[m.end():]
    return out, text


def _lookup_counties(ans: Answer, s: dict, states: list[str], text: str) -> tuple[list[str], str]:
    """FIPS codes of the counties a question names, and the text without their names. The names come from the question
    itself (every county of the states named) and from the model, for spellings the first misses."""
    found: list[str] = []
    for st in states:
        names = data.county_names(st)
        for short in sorted({_short(n) for n in names.values()}, key=len, reverse=True):
            m = re.search(rf"\b{re.escape(short)}\b(\s+{_PLACE_WORD}\b)?", text, re.I)
            if m and (m.group(1) or m.group(0)[0].isupper()):
                exact = [f for f, n in names.items() if n.lower() == re.sub(r"\s+", " ", m.group(0).lower())]
                found += exact or match_county(short, st)
                text = text[:m.start()] + " " + text[m.end():]
    if not states:                               # "Milwaukee County" with no state: only if one state has it
        for m in list(re.finditer(rf"\b((?:[A-Z][\w.'-]*\s+)+){_PLACE_WORD}\b", text, re.I)):
            words = m.group(1).split()
            for i in range(len(words)):          # "Did Dane County": try the longest name first
                name = " ".join(words[i:])
                if name[0].isupper() and any(match_county(name, st) for st in STATE_NAMES):
                    s = {**s, "counties": [*s.get("counties", []), name]}
                    break
    for name in dict.fromkeys(s.get("counties", [])):
        if _short(name) in ("county", "counties", "parish", "") or not re.search(rf"\b{re.escape(_short(name))}\b", text, re.I):
            continue                             # taken above, or not a name
        hits = {st: h for st in (states or STATE_NAMES) if (h := match_county(name, st))}
        if len(hits) > 1:
            ans.problems.append(f"\"{name}\" is in {len(hits)} states ({query._few([STATE_NAMES[c] for c in hits], 4)}). "
                                "Which state?")
        elif hits:
            found += next(iter(hits.values()))
        else:
            near = [f"{n}, {st}" for st in (states or STATE_NAMES) for n in data.county_names(st).values()
                    if _short(name) in n.lower()]
            ans.problems.append(f"There is no county called \"{name}\""
                                + (f" in {' or '.join(STATE_NAMES[c] for c in states)}" if states else "") + "."
                                + (f" Did you mean {' or '.join(near[:3])}?" if near else ""))
        text = re.sub(rf"\b{re.escape(_short(name))}\b(?:\s+{_PLACE_WORD}\b)?", " ", text, flags=re.I)
    return list(dict.fromkeys(found)), text


def _lookup(ans: Answer, s: dict) -> None:
    """Fill ans.queries, or ans.problems, for a question about the published numbers. Where the question's words settle
    a setting they win; the model's value is used where they do not, and the result's title says what was asked.
    # R: panel |> filter(state == st, year == yr, disease == m) |> arrange(desc(rate))"""
    text = re.sub(r"\brates? per (?:100,?000|100k)\b(?: people| population)?|\b(?:aged? )?13\+|\baged? 13 (?:and|or) (?:over|older|up)",
                  " ", ans.question.replace("’", "'"))
    states = states_named(text)
    for c in sorted(states, key=lambda c: -len(STATE_NAMES[c])):
        text = re.sub(rf"(?:{_state_pattern(STATE_NAMES[c])}|\b(?-i:{c})\b)(?:'s)?", " ", text, flags=re.I)
    guess = [c for c in s.get("states", []) if c in STATE_NAMES]
    # "Miami, Florida": the name before a state must be a county, or the answer would be about all of Florida
    if m := re.search(rf"\b((?:[A-Z][\w.'-]+ ?)+),? (?:(?-i:{'|'.join(STATE_NAMES)})\b|(?i:{_ANY_STATE})\b)", ans.question):
        name = re.sub(rf"\s+{_PLACE_WORD}$", "", m.group(1).strip(), flags=re.I)
        if "," in m.group(0) and name not in STATE_NAMES.values() and not measures_named(name):
            s = {**s, "counties": [*s.get("counties", []), name]}
    counties, text = _lookup_counties(ans, s, states, text)
    if guess and not states and not counties and not ans.problems:
        ans.problems.append(f"The model read this as {STATE_NAMES[guess[0]]}, which your question does not name. Name the "
                            "state, or say \"in the United States\".")
    names = {f: n for st in STATE_NAMES for f, n in data.county_names(st).items()} if counties else {}
    if len({_short(names[f]).removesuffix(" city") for f in counties}) < len(counties):
        ans.notes.append("More than one county has that name; all are shown.")

    nonzero = r"\bnon-?zero\b|\b(?:exclud\w*|without|ignor\w*|not counting|except|leaving out)(?: the)?(?: counties with)? zeros?\b"
    above_zero = [query.Limit("cases", ">", 0)] if re.search(nonzero, text, re.I) else []
    text = re.sub(nonzero, " ", text, flags=re.I)
    for pattern, why in NOT_HELD.items():
        if m := re.search(pattern, text, re.I):
            ans.problems.append(why.format(m.group(0).lower()))
    for m in re.finditer(r"([\w.'-]+) (?:counties|parishes|states)\b", " ".join(text.split()), re.I):
        if not re.fullmatch(BEFORE_PLACES, m.group(1), re.I) and not ans.problems:
            ans.problems.append(f"A query covers named counties, whole states or the country; it cannot select by "
                                f"\"{m.group(1).lower()}\".")
    measures = measures_named(text)
    if not measures and re.search(STATUS_WORDS["suppressed"], text, re.I):
        measures = ["hiv_diagnoses"]             # only HIV counts of 1 to 4 are suppressed one county at a time (D-04)
        ans.notes.append("No infection in your question; \"suppressed\" is taken as HIV diagnoses. Say \"HIV "
                         "prevalence\" for the other HIV measure.")
    if not measures:
        ans.problems.append(f"Which infection? Shiny-HIV has {', '.join(LABEL.values())}.")
    if ans.problems:
        return

    # years, then limits and the number of places; any number left over is one this code did not understand
    spans = {m: query.published_years(m, tuple(states)) for m in measures}
    spans = {m: y for m, y in spans.items() if y}
    if not spans:
        ans.problems.append("There is no published data for that.")
        return
    first, last = max(y[0] for y in spans.values()), min(y[-1] for y in spans.values())
    years, period, text = years_named(text, first, last)
    limits, text = limits_named(text)
    text = " ".join(text.split())                # names cut out leave gaps the patterns below would trip on
    top = None
    if m := re.search(rf"\b(?:top|bottom|first|highest|lowest|worst|best) {_NUM}|\b{_NUM}(?= (?:[\w-]+ ){{0,4}}?(?:"
                      r"counties|parishes|states|highest|lowest|worst|best|largest|smallest)\b)", text, re.I):
        top = int(_number(m.group(1) or m.group(2)))
        text = text[:m.start()] + re.sub(_NUM, " ", m.group(0), flags=re.I) + text[m.end():]
    elif (n := s.get("top")) and re.search(rf"\b(?:{n}|{dict(zip(NUMBERS.values(), NUMBERS)).get(n, n)})\b", text, re.I):
        top = n
        text = re.sub(rf"\b{n}\b", " ", text)
    if left := re.search(r"\d[\d,.]*", re.sub(r"\bzero|\b0 ", " ", text)):
        ans.problems.append(f"What is {left.group(0)} for? No setting of the query uses it.")

    says = functools.partial(re.search, string=re.sub(r"\bat (?:least|most)\b|\bmost recent\w*", " ", text), flags=re.I)
    changed, over_time = says(CHANGED), says(OVER_TIME)
    if says(r"\blow\w*(?: |-)to(?: |-)high"):
        orders = ["lowest"]
    elif says(r"\bhigh\w*(?: |-)to(?: |-)low"):
        orders = ["highest"]
    else:
        orders = [o for o, pat in (("highest", HIGH), ("lowest", LOW)) if says(pat)]
    ordered = bool(orders)
    if changed and says(LOW) and (says(UP) or says(DOWN)):
        ans.problems.append("Ask for the largest increase or the largest decrease, not the smallest.")
    if changed and says(DOWN) and not says(UP):
        orders = ["lowest"]                      # the largest decrease is the lowest change
    elif changed and says(UP) and not says(DOWN):
        orders = ["highest"]
    if not ordered and counties:
        orders = ["highest"]                     # "did it fall in Dane County": the order of one row says nothing
    orders = orders or [s.get("order", "highest")]
    value = "rate" if says(r"\brates?\b") else "cases" if says(CASES) or any(
        on == "cases" for on, *_ in limits) else "rate"
    unit = value
    status = s.get("status")
    if status and not says(STATUS_WORDS[status]):
        status = None
    if status is None and says(r"\bsuppress|\bwithheld"):
        status = "suppressed"
    if status is None and not limits and says(r"\b(?:zero|no|0) (?:(?:new|reported|hiv|chlamydia|gonorrhea|syphilis) )*"
                                              r"(?:cases|diagnoses|infections)\b"):
        status = "zero"
    how_many = bool(says(r"\b(?:how many|number of|share of|percent(?:age)? of|proportion of) (?:[\w-]+ ){0,3}?(?:count(?:y|ies)|parish)"))
    how_many |= bool(s.get("count_counties")) and bool(says(r"\bhow many (?!cases|people|new|diagnos|infection)"))
    if counties:
        level = "county"
    elif says(r"^(?:which|what|rank|list|compare)\W+(?:[\w-]+ ){0,3}?states?\b|\b(?:by|among|across) states?\b"):
        level = "state"
    elif says(r"\bcount(?:y|ies)\b|\bparish") or how_many or (ordered and len(states) == 1 and not over_time):
        level = "county"
    elif states or says(r"\bstates?\b"):
        level = "state"
    else:
        level = s.get("level", "county" if ordered else "state")
        if not ordered and not says(r"\bstates?\b"):
            ans.problems.append("Which county or state? A query gives figures for counties and states, not one for the country.")
    if len(states) == 1 and level == "state" and re.search(r"\bstates\b", text, re.I) and ordered:
        states = []

    # one table or several
    if not years and not changed and not over_time:
        ans.notes.append(f"No year in your question, so this is the latest published: {last}.")
    if period and years and years[-1] == last and not re.search(rf"\b{last}\b", ans.question):
        ans.notes.append(f"Published figures end in {last}.")
    if changed:
        if not years and (over_time or not ordered):
            kind, groups = "trend", [tuple(range(first, last + 1))]
        elif len(years) < 2:
            kind, groups = "change", []
            ans.problems.append("Change from which year to which? For example, from 2015 to 2020.")
        else:
            kind, groups = "change", [(years[0], years[-1])]
    elif over_time or (period and not ordered and not says(r"\baverag|\bmean\b|\btotal|\boverall|\bcombined")):
        kind, groups = "trend", [tuple(years or range(first, last + 1))]
    elif period:
        kind, groups = "rank", [tuple(years)]
    elif len(years) > 1 and not ordered and (counties or level == "state"):
        kind, groups = "trend", [tuple(years)]
    else:
        kind, groups = "rank", [(y,) for y in years or [last]]
    if how_many or status:
        if kind != "rank" or any(len(g) > 1 for g in groups):
            ans.problems.append("Counties can be counted or listed by status one year at a time. Which year?")
        elif how_many:
            kind, value = "count", "rate"        # the table is the same for either; the limits say what they are on
        elif status and says(r"suppress|withh[eo]ld") and says(r"\bzeros?\b"):
            ans.problems.append("Ask for suppressed or for zero counties, one at a time; or ask how many there are of each.")
    if says(r"\baverag|\bmean\b") and kind == "rank" and level == "county" and not period:
        ans.problems.append("An average of what? A query can give one rate for several years, or a whole state's rate.")
    percent = kind == "change" and bool(says(r"percent|%|\bfastest|relative|proportion"))
    if (limits or above_zero) and kind in ("change", "trend"):
        ans.problems.append(f"\"{limits[0][3] if limits else 'non-zero'}\" cannot be combined with a comparison of years.")
    if any(on == "percent" for on, *_ in limits):
        ans.problems.append("A limit must be a rate or a number of cases, not a percentage.")
    if says(r"\bthan\b") and len(counties) == 1 and kind == "rank":
        ans.problems.append("A query cannot compare other counties with a named one. Ask for the ranking, or give the rate "
                            "as a number.")
    if says(r"%|\bpercent|\bshares?\b|\bproportion|\bfraction") and kind not in ("change", "count"):
        ans.problems.append("A query does not work out shares or percentages, except of change between two years.")
    limits = tuple([query.Limit(on or unit, op, x) for on, op, x, _ in limits if on != "percent"] + above_zero)
    for m in measures:
        have = spans.get(m, ())
        gone = [y for g in groups for y in g if y not in have]
        if gone:
            where = f" in {' and '.join(STATE_NAMES[c] for c in states)}" if states else ""
            ans.problems.append((f"{LABEL[m]} are published for {have[0]} to {have[-1]}{where}" if have else
                                 f"{LABEL[m]} has no published data{where}") + f", not {query._span(tuple(gone))}."
                                + (" For a later year, ask for a forecast." if have and gone[-1] > have[-1] else ""))
    if ans.problems:
        return
    if level == "state":
        universe, places = (), tuple(states)
    else:
        home = {st for st in STATE_NAMES for f in data.county_names(st) if f in counties} if counties else set()
        # "all counties" means the country only when no state is named
        wide = re.search(NATIONAL, text, re.I) or (not states and says(r"\b(?:all|every) count"))
        universe = () if wide else tuple(states or sorted(home))
        places = tuple(sorted(counties))
    ans.queries = [query.Query(measure=m, years=g, kind=kind, value=value, level=level, states=universe, places=places,
                               order=o, top=None if kind in ("trend", "count") else top, limits=limits,
                               status=None if kind == "count" else status, percent=percent)
                   for m in measures for g in groups for o in (orders if kind in ("rank", "change") else orders[:1])]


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
    if "map_years" in s:
        _row(p, s, "map_years", ", ".join(map(str, s["map_years"])))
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
        a += ["--map-years", *plan.settings["map_years"]] if plan.settings.get("map_years") else []
    else:
        sp = c.spec
        a += ["--mode", sp.mode, "--target", sp.target, "--models", *c.models, "--covariates", *sp.covariates,
              "--weights", sp.weights, "--pool", c.pool, "--basket", *c.basket, "--county", c.county, "--year", c.year_t]
        a += ["--interactions", *sp.interactions] if sp.interactions else []
        a += ["--spatial", *sp.spatial] if sp.spatial else []
    return shlex.join(str(x) for x in a)


def describe(ans: Answer, everything: bool = False, show_sql: bool = False) -> str:
    """The answer as plain text for the terminal. A query is run here; an index or forecast is only described."""
    if ans.declined:
        return f"No plan. {DECLINE[ans.declined]}"
    out = []
    if ans.reply.get("action") == "lookup":
        for q in ans.queries if ans.ready else ():
            res = query.run(q)
            out += [query.text(res, everything), ""]
            if show_sql:
                out += [f"{query.view_sql()};", "", f"{res.sql};", ""]
        out += [f"Note: {n}" for n in ans.notes] + [f"PROBLEM: {n}" for n in ans.problems]
        out.append(f"Source: CDC AtlasPlus county data, {data.STORE.label()}." if ans.ready else
                   "Not answered: settle the problems above and ask again.")
        return "\n".join(out)
    for run in ans.runs:
        p, ok = run[0], all(x.ready for x in run) and not ans.problems
        out += [f"{'STI Index' if p.kind == 'index' else 'Forecast'}: {STATE_NAMES[p.state]}", ""]
        rows = [(a, ", ".join(dict.fromkeys(b for x in run for k, b, _ in x.rows if k == a)), c) for a, _, c in p.rows]
        w = max((len(r[1]) for r in rows), default=0)
        out += [f"  {a:<23} {b:<{min(w, 70)}}  [{c}]" for a, b, c in rows]
        out += [f"  {tag}: {n}" for tag, k in (("Note", "notes"), ("PROBLEM", "problems"))
                for n in dict.fromkeys(n for x in run for n in getattr(x, k))]
        if len(run) > 1:
            out.append(f"  Note: The report maps only its base year, so this is {len(run)} reports, one per year, each with that "
                       f"year as its base; {extract.AT_ONCE} are built at a time. The maps are saved as one image and the reports "
                       "are not kept. To map every year against one base year, in one run, add for example \"base year "
                       f"{run[0].settings['base_year']}\", or answer c.")
        elif "map_years" in p.settings:
            out.append("  Note: Every year is mapped from one run with one base year. The maps are saved as one image and the "
                       "report is not kept.")
        if ok and (len(run) > 1 or "map_years" in p.settings):
            out += ["", "  To run them:" if len(run) > 1 else "  To run it:", f"  queryextract {shlex.join(p.figures.flags())} \\",
                    " \\\n".join(f"    {shlex.quote(command(x))}" for x in run)]
        elif ok:
            out += ["", "  To run it:", f"  {command(p)}"]
            if p.figures:
                out += ["", "  To run it and see only what you asked for:",
                        f"  queryextract {shlex.join(p.figures.flags())} {command(p)}"]
        out.append("")
    out += [f"Note: {n}" for n in ans.notes] + [f"PROBLEM: {n}" for n in ans.problems]
    out.append("Nothing has been run. Check the settings, then run the command above." if ans.ready
               else "Not ready to run: settle the problems above and ask again.")
    return "\n".join(out)
