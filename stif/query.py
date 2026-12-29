"""Questions about the published numbers, answered with DuckDB: rank, list, count, follow over time, compare two years (D-89).

A Query says what is wanted; sql() writes the statement and run() executes it on the app's own Parquet files (the local
data folder, or the pinned release in remote mode). Every value in a statement comes from a fixed list, a FIPS code or a
number; no text from a question or from a language model is ever put into SQL.

Suppressed counts. CDC withholds HIV counts of 1 to 4, so a county can lack a published rate and still have the highest
one: with 6,000 people aged 13+, one case is a rate of 16.7. Dropping such counties and numbering the rest 1, 2, 3 would
be wrong. So each place carries an interval [lo, hi] for its cases and its rate. They are equal when every count is
published; a suppressed HIV count gives 1 and 4 (the panel's cases_lo, cases_hi). Then, ranking from the highest,

    best rank of i  = 1 + #{j != i : lo_j > hi_i}         places above i whatever the withheld counts are
    worst rank of i = 1 + #{j != i : hi_j > lo_i}         places that could be above i

STI cells marked suppressed are whole-state non-reporting, not small counts (D-04): they have no bounds and count as
missing.

# R: con <- DBI::dbConnect(duckdb::duckdb()); DBI::dbGetQuery(con, sql)
"""
from __future__ import annotations

import functools
from dataclasses import dataclass, field

import pandas as pd

from . import data, data_access
from .config import ATLAS_PANEL, HIV_MEASURES, LABEL, MEASURES, POPULATION, STATE_NAMES, STATUSES, STATUS_LABEL

KINDS = ("rank", "trend", "change", "count")
SHOWN = 20                               # places printed when the question gives no number
SMALL_COUNT = 20                         # Poisson relative standard error 1/sqrt(20) = 22%
PER = {"age13": "per 100,000 aged 13+", "total": "per 100,000"}


@dataclass(frozen=True)
class Limit:
    """A condition such as "at least 20 cases": on "rate" or "cases", with op one of > >= < <=."""
    on: str
    op: str
    x: float


@dataclass(frozen=True)
class Query:
    """One table for one measure.
    rank    places in order of their value; over several years, the rate of the whole period
    trend   the value in each year
    change  the value in the last year minus the first (or in percent)
    count   how many counties are published, zero, suppressed or missing, and how many meet the limits
    `states` empty means the whole country. `places` (FIPS codes, or state codes at the state level) picks the rows to
    show; ranks are still among all places of the states."""
    measure: str
    years: tuple[int, ...]
    kind: str = "rank"
    value: str = "rate"
    level: str = "county"
    states: tuple[str, ...] = ()
    places: tuple[str, ...] = ()
    order: str = "highest"
    top: int | None = None
    limits: tuple[Limit, ...] = ()
    status: str | None = None
    percent: bool = False

    def __post_init__(self):
        """Everything that reaches the SQL text is checked here, whoever built the query."""
        ok = (self.measure in MEASURES and self.kind in KINDS and self.value in ("rate", "cases")
              and self.level in ("county", "state") and self.order in ("highest", "lowest")
              and self.status in (None, *STATUSES) and set(self.states) <= set(STATE_NAMES)
              and all((len(f) == 5 and f.isdigit()) if self.level == "county" else f in STATE_NAMES for f in self.places)
              and self.years and all(isinstance(y, int) for y in self.years)
              and list(self.years) == sorted(set(self.years))
              and all(c.on in ("rate", "cases") and c.op in (">", ">=", "<", "<=") and isinstance(c.x, (int, float))
                      for c in self.limits)
              and (self.kind != "change" or len(self.years) == 2) and (self.status is None or len(self.years) == 1)
              and (self.kind != "count" or (len(self.years) == 1 and self.level == "county"))
              and (self.top is None or self.top > 0))
        if not ok:
            raise ValueError(f"not a valid query: {self}")


@dataclass
class Result:
    query: Query
    table: pd.DataFrame                  # every place, before the cut to the rows shown
    sql: str
    notes: list[str] = field(default_factory=list)


# ---------------------------------------------------------------------------------------------------------------------
# DuckDB
# ---------------------------------------------------------------------------------------------------------------------
def _file(path) -> str:
    where = data.STORE.url(path) if data.STORE.remote else str(data.STORE.local_path(path))
    return "'" + where.replace("'", "''") + "'"


def view_sql() -> str:
    """The table every query reads: the county panel with each measure's own denominator, as data.panel() has it, but
    for one thing. Where CDC publishes counts without rates (HIV in Connecticut before 2020, three South Dakota cells),
    the population is only an estimate carried from later years, so it is blank for that state and year: no rate is made
    up for it."""
    hiv = ", ".join(f"'{m}'" for m in HIV_MEASURES)
    return f"""CREATE OR REPLACE VIEW county_year AS
WITH pop AS (
  SELECT fips, year, max(population) FILTER (source = 'atlas_total') AS pop_total,
         max(population) FILTER (source = 'atlas_13plus') AS pop13
  FROM read_parquet({_file(POPULATION)}) GROUP BY fips, year)
SELECT a.fips, a.state, a.county, a.disease AS measure, a.year::INTEGER AS year, a.obs_status AS status,
       a.cases, a.rate, a.cases_lo, a.cases_hi,
       CASE WHEN bool_or(a.cases > 0 AND a.rate IS NULL) OVER (PARTITION BY a.state, a.disease, a.year) THEN NULL
            WHEN a.disease IN ({hiv}) THEN pop.pop13 ELSE pop.pop_total END AS population
FROM read_parquet({_file(ATLAS_PANEL)}) a LEFT JOIN pop USING (fips, year)"""


@functools.lru_cache(maxsize=4)
def _connection(view: str):
    """An in-memory DuckDB with the view, kept for the life of the process; one per data location."""
    if data.STORE.remote:
        con = data_access._connect()                         # loads httpfs
    else:
        import duckdb
        con = duckdb.connect(":memory:")
    con.execute(view)
    return con


def execute(statement: str) -> pd.DataFrame:
    # R: DBI::dbGetQuery(con, statement)
    cur = _connection(view_sql()).cursor()
    try:
        return cur.execute(statement).df()
    finally:
        cur.close()


@functools.lru_cache(maxsize=256)
def published_years(measure: str, states: tuple[str, ...] = ()) -> tuple[int, ...]:
    """Years in which at least one county of the states has a published count."""
    where = f"measure = '{measure}' AND cases IS NOT NULL" + _in("state", states)
    return tuple(int(y) for y in execute(f"SELECT DISTINCT year FROM county_year WHERE {where} ORDER BY year")["year"])


# ---------------------------------------------------------------------------------------------------------------------
# The statement
# ---------------------------------------------------------------------------------------------------------------------
def _in(column: str, values) -> str:
    return f" AND {column} IN ({', '.join(repr(v) for v in values)})" if values else ""


def _places(q: Query, by_year: bool) -> str:
    """One row per place (and year): intervals for cases (c_lo, c_hi) and rate (r_lo, r_hi).

    A county needs every year of the period. A state is the sum of its counties that report; `missing` counts the
    county-years left out of both its cases and its population."""
    county = q.level == "county"
    key = "fips, state, county" if county else "state"
    year = ", year" if by_year else ""
    n_years = 1 if by_year else len(q.years)
    whole = f"count(*) FILTER (ok) = {n_years}" if county else "count(*) FILTER (ok) > 0"
    rate = "100000 * sum(cases_{0}) FILTER (ok AND population > 0) / sum(population) FILTER (ok AND population > 0)"
    if county and n_years == 1:                              # the published rate itself, not one worked out again
        rate = "coalesce(max(rate), " + rate + ")"
    full = f"count(*) FILTER (ok AND population > 0) = {n_years}" if county else "true"
    return f"""SELECT {key}{year}, {'fips' if county else 'state'} AS id,
         CASE WHEN {whole} THEN sum(cases_lo) FILTER (ok) END AS c_lo,
         CASE WHEN {whole} THEN sum(cases_hi) FILTER (ok) END AS c_hi,
         CASE WHEN {whole} AND {full} THEN {rate.format('lo')} END AS r_lo,
         CASE WHEN {whole} AND {full} THEN {rate.format('hi')} END AS r_hi,
         {'max(status)' if county and n_years == 1 else 'NULL'} AS status,
         count(*) AS cells, count(*) FILTER (NOT ok) AS missing
  FROM (SELECT *, cases_lo IS NOT NULL AS ok FROM county_year
        WHERE measure = '{q.measure}' AND year IN ({', '.join(map(str, q.years))}){_in('state', q.states)})
  GROUP BY {key}{year}"""


def sql(q: Query) -> str:
    """The statement for a query, on the county_year view.
    # R: panel |> group_by(fips) |> summarise(...) |> mutate(rank = min_rank(desc(value)))"""
    v = "r" if q.value == "rate" else "c"
    key = "fips, state, county" if q.level == "county" else "state"
    if q.kind == "trend":
        show = _in("id", q.places)
        return (f"WITH p AS (\n  {_places(q, True)})\nSELECT *, {v}_lo AS lo, {v}_hi AS hi FROM p WHERE true{show}\n"
                "ORDER BY id, year")
    if q.kind == "change":
        a, b = q.years
        lo, hi = "b.{0}_lo - a.{0}_hi".format(v), "b.{0}_hi - a.{0}_lo".format(v)
        if q.percent:                                        # no percent change from zero
            lo = "CASE WHEN a.{0}_lo > 0 THEN 100 * (b.{0}_lo / a.{0}_hi - 1) END".format(v)
            hi = "CASE WHEN a.{0}_lo > 0 THEN 100 * (b.{0}_hi / a.{0}_lo - 1) END".format(v)
        # rounded so that two published figures give an exact difference (8.1 - 8.0 is not 0.0999...)
        m = f"""p AS (
  {_places(q, True)}),
m AS (
  SELECT {', '.join('b.' + k for k in key.split(', '))}, b.id, b.status, a.status AS status_first,
         a.{v}_lo AS first_lo, a.{v}_hi AS first_hi, b.{v}_lo AS last_lo, b.{v}_hi AS last_hi,
         a.c_lo AS c_first_lo, b.c_lo, b.c_hi, b.cells + a.cells AS cells, a.missing + b.missing AS missing,
         round({lo}, 6) AS lo, round({hi}, 6) AS hi
  FROM p a JOIN p b ON a.id = b.id AND a.year = {a} AND b.year = {b})"""
    else:
        m = f"m AS (\n  SELECT *, {v}_lo AS lo, {v}_hi AS hi FROM (\n  {_places(q, False)}))"
    up = q.order == "highest"
    above = "x.lo > m.hi" if up else "x.hi < m.lo"
    maybe = "x.hi > m.lo" if up else "x.lo < m.hi"
    direction = "DESC" if up else "ASC"
    return f"""WITH {m}
SELECT *, lo = hi AS exact,
       CASE WHEN lo = hi THEN rank() OVER (PARTITION BY lo = hi ORDER BY lo {direction}) END AS rank,
       CASE WHEN lo IS NOT NULL THEN 1 + (SELECT count(*) FROM m x WHERE x.id <> m.id AND {above}) END AS rank_best,
       CASE WHEN lo IS NOT NULL THEN 1 + (SELECT count(*) FROM m x WHERE x.id <> m.id AND {maybe}) END AS rank_worst
FROM m
ORDER BY (lo + hi) / 2 {direction} NULLS LAST, id"""


def run(q: Query) -> Result:
    """Run a query. The table has every place of the states; view() cuts it to the rows to show."""
    statement = sql(q)
    t = execute(statement)
    names = {f: n for f, n in t[["id", "county"]].itertuples(index=False)} if q.level == "county" else STATE_NAMES
    t.insert(0, "place", [names[i] for i in t["id"]])
    if q.level == "county" and len(q.states) != 1:
        t["place"] += ", " + t["state"]
    res = Result(q, t, statement)
    res.notes = _notes(res)
    return res


def meets(t: pd.DataFrame, limits: tuple[Limit, ...]) -> tuple[pd.Series, pd.Series]:
    """Which places meet every limit for certain, and which could, given their withheld counts."""
    sure = maybe = pd.Series(True, index=t.index)
    for c in limits:
        lo, hi = (t["r_lo"], t["r_hi"]) if c.on == "rate" else (t["c_lo"], t["c_hi"])
        # a NaN compares as False, so a place with no data meets nothing
        test = {">": pd.Series.gt, ">=": pd.Series.ge, "<": pd.Series.lt, "<=": pd.Series.le}[c.op]
        up = c.op[0] == ">"
        sure, maybe = sure & test(lo if up else hi, c.x), maybe & test(hi if up else lo, c.x)
    return sure, maybe


def _hides_zeros(q: Query) -> bool:
    """A list from the highest down stops before the counties with none; they are all tied, and a note counts them."""
    return (q.kind, q.level, q.order) == ("rank", "county", "highest") and not (q.places or q.status or q.limits)


def view(res: Result, everything: bool = False) -> pd.DataFrame:
    """The rows to show: the places asked for, or those that can be ranked, down to the number asked for. Places tied
    with the last one shown are kept."""
    q, t = res.query, res.table
    if q.kind == "trend":
        return t
    if q.places:
        t = t[t["id"].isin(q.places)]
    elif q.status:
        t = t[t["status"] == q.status]
    else:
        # with a limit, a county whose withheld count meets it for certain belongs: "fewer than 5 cases" includes 1 to 4
        ranked = t["exact"].fillna(False).astype(bool) | (q.level == "state") | bool(q.limits)
        t = t[t["lo"].notna() & ranked]
        if _hides_zeros(q) and not everything and (t["hi"] > 0).any():
            t = t[t["hi"] > 0]
    if q.limits:
        t = t[meets(t, q.limits)[0]]
    n = q.top or (None if everything else SHOWN)
    if n is None or len(t) <= n:
        return t
    if q.top and q.level == "county" and not q.status and t["rank"].notna().all():       # the 3rd and 4th may be equal
        return t[t["rank"] <= t["rank"].iloc[n - 1]]
    return t.head(n)


# ---------------------------------------------------------------------------------------------------------------------
# What to know about the numbers
# ---------------------------------------------------------------------------------------------------------------------
def _few(names, n: int = 6) -> str:
    names = list(names)
    return ", ".join(names[:n]) + (f" and {len(names) - n} more" if len(names) > n else "")


def _notes(res: Result) -> list[str]:
    q, t, out = res.query, res.table, []
    several = len(q.years) > 1
    if q.level == "state":
        out.append("State figures are added up here from county data, so they can differ from CDC's own state figures."
                   + (" A range covers the counts CDC withholds." if (t["c_lo"] < t["c_hi"]).any() else ""))
        mine = t[t["id"].isin(q.places)] if q.places else t
        empty = mine[mine["lo"].isna()]
        if len(empty) and q.kind != "trend":
            out.append(f"No published {q.value if q.value == 'rate' else 'count'}: {_few(empty['place'])}.")
        gaps = mine[(mine["missing"] > 0) & mine["lo"].notna()]
        if len(gaps):
            out.append(f"Some counties have no data and are left out of: {_few(dict.fromkeys(gaps['place']))}.")
    if q.kind == "rank" and several:
        out.append(f"One figure for all of {_span(q.years)}: "
                   + ("cases added up over the years." if q.value == "cases" else
                      "all cases divided by all person-years. It is not a published rate."))
    if q.kind in ("trend", "count"):
        if q.kind == "trend" and (t["lo"] < t["hi"]).any() and q.level == "county":
            out.append("A range is a year in which CDC withheld a count of 1 to 4.")
        for name, g in t.groupby("place") if q.kind == "trend" and t["id"].nunique() <= 4 else ():
            top = g.loc[g["lo"].idxmax()] if g["lo"].notna().any() else None
            if top is not None and len(g) > 2 and (g.loc[g.index != top.name, "hi"].dropna() < top["lo"]).all():
                out.append(f"{name} was highest in {int(top['year'])}.")
        return out
    shown = view(res)
    lost = t[t["lo"].isna()]
    if q.level == "county":
        held = t[t["lo"].notna() & (t["lo"] != t["hi"])]
        if len(held) and not q.status:
            when = "in at least one of these years" if several else "in this year"
            out.append(f"CDC withholds counts of 1 to 4: {len(held)} of {len(t)} counties have one {when}, so they have "
                       "no published figure to rank. \"Possible rank\" allows for them.")
            if q.order == "highest" and q.kind == "rank" and len(shown) and not q.limits and not q.places:
                first = shown.iloc[0]
                over = held[held["lo"] > first["hi"]]
                if len(over):
                    out.append(f"Certainly higher than {first['place']}, even with 1 withheld case a year: "
                               f"{_few(over['place'])}.")
        if q.limits:
            sure, maybe = meets(t, q.limits)
            if (maybe & ~sure).any():
                out.append(f"{int((maybe & ~sure).sum())} more counties could meet the condition; their counts are "
                           "withheld.")
        zeros = t["hi"].eq(0) & t["exact"].fillna(False).astype(bool)
        if _hides_zeros(q) and zeros.any() and (shown["hi"] > 0).any():
            out.append(f"{int(zeros.sum())} counties have a published figure of zero and are not listed.")
        if len(lost) and not q.status:
            zero = q.percent and lost["first_lo"].eq(0).any()
            out.append(f"{len(lost)} of {len(t)} counties cannot be placed: no published {'rate' if q.value == 'rate' else 'count'}"
                       + (", or a first year of zero, from which there is no percent change." if zero else "."))
    if q.value == "rate" and q.level == "county" and len(shown):
        few = shown["c_lo"].lt(SMALL_COUNT) & shown["c_hi"].gt(0)
        if q.kind == "change":
            few |= shown["c_first_lo"].lt(SMALL_COUNT) & shown["first_hi"].gt(0)
        if few.any():
            out.append(f"{int(few.sum())} of the {len(shown)} rates shown {'use' if q.kind == 'change' else 'rest on'} "
                       f"fewer than {SMALL_COUNT} cases, so chance alone moves them by more than a fifth (relative "
                       "standard error over 22%).")
    return out


# ---------------------------------------------------------------------------------------------------------------------
# As text
# ---------------------------------------------------------------------------------------------------------------------
def _span(years: tuple[int, ...]) -> str:
    if len(years) == 1:
        return str(years[0])
    run_ = years[-1] - years[0] + 1 == len(years)
    return f"{years[0]} to {years[-1]}" if run_ else " and ".join(map(str, years)) if len(years) == 2 else \
        ", ".join(map(str, years))


def _where(q: Query) -> str:
    if q.level == "state" and q.places:
        return " and ".join(STATE_NAMES[s] for s in q.places)
    return " and ".join(STATE_NAMES[s] for s in q.states) or "the United States"


def title(q: Query) -> str:
    """What the query was taken to ask, in one line."""
    unit = "cases" if q.value == "cases" else f"rate {PER[MEASURES[q.measure]['denom']]}"
    places = "counties" if q.level == "county" else "states"
    head = f"{LABEL[q.measure]}, {_where(q)}, {_span(q.years)}: "
    cond = "".join(f"; {c.on} {c.op} {c.x:,g}" for c in q.limits)
    if q.kind == "count":
        return head + "number of counties" + cond
    if q.kind == "trend":
        return head + unit + " by year"
    what = f"{'percent ' if q.percent else ''}change in {unit}" if q.kind == "change" else unit
    if q.status:
        return head + f"counties whose figure is {STATUS_LABEL[q.status]}" + cond
    if q.places:
        return head + f"{what}, with the rank among all {places}" + cond
    return head + f"{places} by {what}, {q.order} first" + cond


def _num(lo, hi, value: str, signed: bool = False, end: str = "") -> str:
    if pd.isna(lo) or pd.isna(hi):
        return "no data"
    f = ("{:+,.1f}" if signed else "{:,.1f}") if value == "rate" else ("{:+,.0f}" if signed else "{:,.0f}")
    a, b = f.format(lo) + end, f.format(hi) + end
    return a if a == b else f"{a} to {b}"


def _grid(head: list[str], rows: list[list[str]]) -> list[str]:
    w = [max(len(r[i]) for r in [head, *rows]) for i in range(len(head))]
    left = {i for i, h in enumerate(head) if h in ("County", "State")}
    return ["  " + "  ".join(c.ljust(w[i]) if i in left else c.rjust(w[i]) for i, c in enumerate(r)).rstrip()
            for r in [head, *rows]]


def count_table(res: Result) -> pd.DataFrame:
    """Counties per state in each status, and with limits, how many meet them for certain and at most."""
    t = res.table
    n = pd.crosstab(t["state"], t["status"]).reindex(columns=list(STATUSES), fill_value=0)
    n["counties"] = n.sum(axis=1)
    if res.query.limits:
        sure, maybe = meets(t, res.query.limits)
        n["meets"], n["could_meet"] = sure.groupby(t["state"]).sum(), maybe.groupby(t["state"]).sum()
    if len(n) > 1:
        n.loc["All"] = n.sum()
    return n


def text(res: Result, everything: bool = False) -> str:
    """The result as plain text for the terminal."""
    q, out = res.query, [title(res.query), ""]
    place = "County" if q.level == "county" else "State"
    if q.kind == "count":
        n = count_table(res)
        head = ["State", *(["Meet the condition"] if q.limits else []), *(STATUS_LABEL[s] for s in STATUSES), "Counties"]
        meet = [[f"{a}" if a == b else f"{a} to {b}"] for a, b in zip(n["meets"], n["could_meet"])] if q.limits else \
            [[]] * len(n)
        out += _grid(head, [[STATE_NAMES.get(s, s), *m, *(str(r[c]) for c in (*STATUSES, "counties"))]
                            for (s, r), m in zip(n.iterrows(), meet)])
    elif q.kind == "trend":
        t = res.table
        last = t.groupby("id")["lo"].last().sort_values(ascending=False, na_position="last")
        ids = list(last.index if everything else last.index[:SHOWN])
        cell = {(r.id, r.year): _num(r.lo, r.hi, q.value) for r in t.itertuples()}
        names = t.drop_duplicates("id").set_index("id")["place"]
        if len(ids) <= 4:                                    # years down the side
            head = ["Year", *(names[i] for i in ids)]
            out += _grid(head, [[str(y), *(cell.get((i, y), "no data") for i in ids)] for y in q.years])
        else:
            out += _grid([place, *map(str, q.years)],
                         [[names[i], *(cell.get((i, y), "no data") for y in q.years)] for i in ids])
        if len(ids) < len(last):
            out.append(f"  ({len(ids)} of {len(last)} shown, highest in {q.years[-1]} first; --all for the rest)")
    else:
        t = view(res, everything)
        ranges = q.status is None and (res.table["lo"] < res.table["hi"]).any()
        ranked = q.status is None and len(res.table) > 1
        head = [*(["Rank"] if ranked and q.level == "county" else []), place]
        if q.kind == "change":
            head += [str(q.years[0]), str(q.years[1]), "Change"]
        else:
            head += ["Rate", "Cases"] if q.value == "rate" else ["Cases", "Rate"]
        head += ["Possible rank" if q.level == "county" or ranges else "Rank"] if ranked and (
            ranges or q.level == "state") else []
        rows = []
        for r in t.itertuples():
            row = [*(["-" if pd.isna(r.rank) else str(int(r.rank))] if head[0] == "Rank" else []), r.place]
            if q.kind == "change":
                row += [_num(r.first_lo, r.first_hi, q.value), _num(r.last_lo, r.last_hi, q.value),
                        _num(r.lo, r.hi, "rate" if q.percent else q.value, True, "%" if q.percent else "")]
            else:
                cells = [_num(r.r_lo, r.r_hi, "rate"), _num(r.c_lo, r.c_hi, "cases")]
                row += cells if q.value == "rate" else cells[::-1]
            if len(head) > len(row):
                row.append("-" if pd.isna(r.rank_best) else f"{int(r.rank_best)}" if r.rank_best == r.rank_worst
                           else f"{int(r.rank_best)} to {int(r.rank_worst)}")
            rows.append(row)
        out += _grid(head, rows) if rows else ["  No place qualifies."]
        total = len(view(res, True))
        if q.top is None and len(t) < total:
            out.append(f"  ({len(t)} of {total} shown; --all for the rest)")
        elif q.top and len(t) > q.top:
            out.append(f"  ({len(t)} rows for {q.top}: the last ones are tied)")
    return "\n".join([*out, "", *(f"  Note: {n}" for n in res.notes)]).rstrip()
