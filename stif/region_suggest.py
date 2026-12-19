"""Suggested starting regions for the STI Index: contiguous groups of counties with similar rates (D-86, Methods M12).

On a graph of the state's counties joined by shared borders (queen adjacency, not images):
    levels()      one number per county: the mean over the selection window of log1p(rate) minus that year's state mean
    merge()       starting from single counties, adjacent groups are joined at the lowest Ward cost: first until every
                  group has at least m counties, then until at most k groups are left
    suggest()     both steps for a state, metric and window, with the region numbers (R1 has the highest rates)
Phase 1 (scripts/eval_region_suggest.py) compared this with basins of the level surface, the app's k-means and random
regions; basins described later rates worse, so they are not used here.

`RegionSource` says where a run's regions came from. It travels with the IndexConfig, so the record, the warnings and
the reproduction code all read the same thing. Nothing here reads an HIV-on-STI result.

# R: levels: rowMeans(sweep(log1p(Y), 2, colMeans(log1p(Y), na.rm = TRUE)), na.rm = TRUE);
#    merge: rgeoda::schc(k, queen_weights, L, method = "ward") is the version without a minimum size
"""
from __future__ import annotations

import functools
from dataclasses import dataclass, replace

import numpy as np
import pandas as pd

from . import data, spatial
from .config import HIV_MEASURES, LABEL, REGIONS, STATE_NAMES, STIS

MAX_REGIONS = 4
MIN_COUNTIES = 5                 # default minimum region size, m
SMALLEST_REGION = 3              # the least m the app offers: cluster-robust intervals need three counties (D-31)
MIN_SHARE = 0.5                  # a county needs a rate in at least this share of the window's years
METRICS = {"sti": STIS, "hiv": ("hiv_prevalence", "hiv_diagnoses")}     # the first of each is the default
SUPPRESSED_CASES = 2.5           # a suppressed HIV count (1 to 4) enters the level at this many cases

EXPLORATORY = ("Exploratory. These regions were suggested by an algorithm from {metric}, {years}. They describe where "
               "rates are similar and are not evidence that the regions differ. For inference, use regions defined by "
               "your research question, such as service planning areas, and chosen before viewing results.")
LOWERED = ("No split with at least {default} counties per region was found for {state}, so the minimum was lowered to "
           "{m}. Intervals for a region this small rest on very few counties and can change a lot if one is added or "
           "removed.")                                                 # D-86; only when the default minimum fell back
LOWERED_LARGE = ("Merging with at least {default} counties per region left a single region in {state}, so the minimum was "
                 "lowered to {m}. Every region it then suggested still has at least {default} counties.")
STI_PRECISION = ("Counties in these regions have similar STI rates, and the regression slope is learned from the differences "
                 "between them: expect wider intervals than with geographic regions.")        # beside the STI preview
WATER = ("Neighbours are counties that share a boundary in the Census file, and some boundaries run through water, so a "
         "region can cross a bay or a lake.")                                                # beside every preview
HIV_WARNING = ("These regions were drawn using HIV rates, the outcome in the regressions. Slopes from the year-effects "
               "model are likely biased toward zero and their intervals and p-values are unreliable. Prefer the "
               "two-way fixed effects results.")
HIV_POOLED = "Pooled OLS has no county effects either, so its slopes are pulled toward zero in the same way."
HIV_SHORT = ("Regions drawn on HIV rates: year-effects slopes are likely biased toward zero. Prefer the two-way fixed "
             "effects results.")                                        # printed inside the figures


class SuggestError(ValueError):
    """No regions can be suggested; the message says why in plain words."""


@dataclass(frozen=True)
class RegionSource:
    """Where a run's regions came from, when they were suggested (None on the IndexConfig when they were not).
    `modified` is True when the assignment in use is no longer the suggested one. `lowered` is True when `m` is
    SMALLEST_REGION because the default MIN_COUNTIES left a single region; `smallest` is then the size of the smallest
    region suggested. suggest() sets both, the user does not."""
    metric: str
    years: tuple[int, int]
    k: int = MAX_REGIONS
    m: int = MIN_COUNTIES
    method: str = "ward"
    modified: bool = False
    lowered: bool = False
    smallest: int | None = None

    @property
    def asked_m(self) -> int:
        """The minimum that was asked for: the default when it was lowered automatically, otherwise `m`."""
        return MIN_COUNTIES if self.lowered else self.m

    @property
    def kind(self) -> str:
        return "hiv" if self.metric in HIV_MEASURES else "sti"

    @property
    def label(self) -> str:
        return "Suggested from HIV rates" if self.kind == "hiv" else "Suggested from STI rates"

    @property
    def described(self) -> str:
        m = LABEL[self.metric]
        a, b = self.years
        return (m if m.startswith("HIV") else m[0].lower() + m[1:]) + (f", {a}-{b}" if a != b else f", {a}")

    def record(self) -> dict:
        """The record block `region_selection` (stif/records.py): settings only. `min_counties` is the minimum used;
        `min_counties_lowered_from` is there only when the app lowered it, so other records keep their hash."""
        return {"source": self.label, "metric": self.metric, "window": list(self.years), "max_regions": self.k,
                "min_counties": self.m, **({"min_counties_lowered_from": MIN_COUNTIES,
                                                  "smallest_suggested_region": self.smallest} if self.lowered else {}),
                "method": METHOD_TEXT[self.method], "method_key": self.method,
                **({"suppressed_counts": f"HIV counts of 1 to 4 enter the county level at {SUPPRESSED_CASES} cases"}
                   if self.kind == "hiv" else {}),
                "modified": self.modified}

    @classmethod
    def from_record(cls, b: dict | None) -> "RegionSource | None":
        return cls(b["metric"], tuple(int(y) for y in b["window"]), int(b["max_regions"]), int(b["min_counties"]),
                   b.get("method_key", "ward"), bool(b.get("modified")),
                   b.get("min_counties_lowered_from") is not None, b.get("smallest_suggested_region")) if b else None


METHOD_TEXT = {"ward": "county level = mean over the window of log1p(rate) minus the state mean that year; Ward merging "
                       "of counties that share a border, first until every region has min_counties, then to at most "
                       "max_regions"}


# ---- warnings (one wording for the app, the PDF, the exports and the generated scripts) ------------------------------
def exploratory_note(cfg) -> str:
    """The exploratory sentence for a run with suggested regions, or ''. It ends with lowered_note() when that applies, so
    the proviso goes wherever this sentence goes: the app, the PDF, the exports and the generated scripts."""
    src = getattr(cfg, "region_source", None)
    if src is None:
        return ""
    metric, years = src.described.rsplit(", ", 1)
    low = lowered_note(cfg)
    return (EXPLORATORY.format(metric=metric, years=years)
            + (" The regions were then changed by hand." if src.modified else "") + (f" {low}" if low else ""))


def lowered_note(cfg) -> str:
    """The proviso for a run whose minimum region size was lowered automatically, or ''."""
    src = getattr(cfg, "region_source", None)
    if src is None or not src.lowered:
        return ""
    text = LOWERED_LARGE if (src.smallest or 0) >= MIN_COUNTIES else LOWERED      # merging at 3 can still end above 5
    return text.format(default=MIN_COUNTIES, m=src.m, state=STATE_NAMES.get(cfg.state, cfg.state))


def drawn_on_hiv(cfg) -> bool:
    """Whether the run's regions were suggested from HIV rates (modified by hand or not)."""
    src = getattr(cfg, "region_source", None)
    return src is not None and src.kind == "hiv"


def hiv_note(cfg, pooled: bool = False) -> str:
    """The HIV warning that goes beside every year-effects slope when the regions were drawn on HIV rates, or ''.
    `pooled` adds the sentence for the pooled OLS slopes, which have no county effects either."""
    return (HIV_WARNING + (" " + HIV_POOLED if pooled else "")) if drawn_on_hiv(cfg) else ""


def hiv_short(cfg) -> str:
    """The one-line version printed inside figures, which may be shared without their caption, or ''."""
    return HIV_SHORT if drawn_on_hiv(cfg) else ""


# =====================================================================================================================
# The graph
# =====================================================================================================================
def county_graph(fips: list[str]) -> tuple[list[set[int]], list[tuple[int, int]]]:
    """Neighbour sets (by position in `fips`) from queen adjacency inside the state, and the bridges added.

    A graph in several pieces (islands, or counties cut off by one without data) is joined by the shortest
    centroid-to-centroid link between pieces, one at a time, so that a small piece can reach the minimum size. Every
    link added is returned. The Census file also has neighbours that meet only in water (Talbot and Anne Arundel, MD,
    across Chesapeake Bay); those are ordinary neighbours here and are not returned (WATER says so on screen).
    # R: spdep::poly2nb(queen = TRUE); spdep::n.comp.nb()$nc; then the nearest pair of centroids between components
    """
    idx = {f: i for i, f in enumerate(fips)}
    nbr: list[set[int]] = [set() for _ in fips]
    e = spatial.edges(tuple(fips), "queen", cross_state=False)
    for a, b in zip(e["fips"], e["nbr"]):
        if a in idx and b in idx and a != b:
            nbr[idx[a]].add(idx[b])
            nbr[idx[b]].add(idx[a])
    bridges = []
    comp = components(nbr)
    if max(comp, default=0) > 0:
        info = data.county_info().drop_duplicates("fips").set_index("fips").reindex(fips)
        lon, lat = info["lon"].to_numpy(float), info["lat"].to_numpy(float)
        D = spatial._haversine(lon[:, None], lat[:, None], lon[None, :], lat[None, :])
        D = np.where(np.isfinite(D), D, 1e9)
        while max(comp) > 0:
            c = np.asarray(comp)
            apart = np.where(c[:, None] != c[None, :], D, np.inf)
            i, j = np.unravel_index(int(np.argmin(apart)), apart.shape)
            nbr[i].add(int(j))
            nbr[j].add(int(i))
            bridges.append((int(min(i, j)), int(max(i, j))))
            comp = components(nbr)
    return nbr, bridges


def components(nbr: list[set[int]], keep: set[int] | None = None) -> list[int]:
    """Connected-component number of every vertex (of `keep`; -1 outside it), numbered by first appearance.
    # R: igraph::components(g)$membership - 1"""
    out, c = [-1] * len(nbr), 0
    for s in range(len(nbr)):
        if out[s] >= 0 or (keep is not None and s not in keep):
            continue
        stack = [s]
        out[s] = c
        while stack:
            for v in nbr[stack.pop()]:
                if out[v] < 0 and (keep is None or v in keep):
                    out[v] = c
                    stack.append(v)
        c += 1
    return out


# =====================================================================================================================
# County levels
# =====================================================================================================================
def published_years(state: str, metric: str, fips: list[str] | None = None) -> list[int]:
    """Years in which the metric has a published rate for at least half of the counties (the app's county map).
    # R: filter(!is.na(rate)) |> count(year) |> filter(n >= length(fips) / 2) |> pull(year)"""
    fips = suggest_counties(state) if fips is None else fips
    d = data.state_frame(state, "mid")
    d = d[(d["disease"] == metric) & d["fips"].isin(fips) & d["rate_used"].notna()]
    n = d.groupby("year")["fips"].nunique()
    return [int(y) for y in n.index[n >= len(fips) / 2]]


def suggest_counties(state: str) -> list[str]:
    """The counties the Regions tab draws and can assign (Connecticut: the nine planning regions)."""
    d = data.state_frame(state, "exclude")
    have = set(d.loc[d["rate"].notna(), "fips"])
    return sorted([f for f in data.map_fips(state, "hiv_prevalence", 2023) if f in have] or have)


def window_rates(state: str, metric: str, years: tuple[int, int], fips: list[str],
                 rule: str = "mid") -> pd.DataFrame:
    """County x year matrix of rates in the window. A suppressed HIV count is 1 to 4 cases, never zero: it enters at
    `rule` ("mid" = 2.5 cases over the 13+ population, the app's midpoint setting; "lower", "upper"; "exclude" leaves
    it out). A suppressed STI rate has no bounds (D-04) and stays missing."""
    d = data.state_frame(state, rule)
    d = d[(d["disease"] == metric) & d["year"].between(*years) & d["fips"].isin(fips)]
    return d.pivot_table(index="fips", columns="year", values="rate_used").reindex(index=fips)


def levels(rates: pd.DataFrame) -> pd.Series:
    """L_i = mean over the window's years of [log1p(y_it) - mean_j log1p(y_jt)], over the years county i has a rate;
    missing when it has one in fewer than half of the window's years. Subtracting the year's mean first keeps a county
    with a missing year from looking high or low because of the state's trend.
    # R: rowMeans(sweep(log1p(Y), 2, colMeans(log1p(Y), na.rm = TRUE)), na.rm = TRUE)"""
    z = np.log1p(rates)
    z = z.loc[:, z.notna().any()]
    if z.shape[1] == 0:
        return pd.Series(np.nan, index=rates.index)
    dev = z - z.mean(axis=0)
    return dev.mean(axis=1).where(dev.notna().mean(axis=1) >= MIN_SHARE)


# =====================================================================================================================
# Merging
# =====================================================================================================================
def ward_cost(na: int, sa: float, nb: int, sb: float) -> float:
    """Increase in the within-group sum of squares when two groups are joined: n_a n_b / (n_a + n_b) (mean gap)^2."""
    return na * nb / (na + nb) * (sa / na - sb / nb) ** 2


def merge(L: np.ndarray, nbr: list[set[int]], start: np.ndarray, k: int, m: int, cost=None) -> np.ndarray:
    """Join adjacent groups, always the pair with the lowest Ward cost, in two passes: first only pairs in which at
    least one group has fewer than m counties, until none has; then any pair, until at most k groups are left.
    Ties go to the pair with the lowest positions. Only adjacent groups are ever joined, so a group that starts
    connected stays connected. `cost(a, b)` replaces the Ward cost (random regions, in the evaluation script).
    # R: the same loop over an adjacency list; stats::hclust cannot hold the contiguity or the minimum size"""
    lab = np.unique(start, return_inverse=True)[1]
    first = {int(c): int(np.flatnonzero(lab == c)[0]) for c in np.unique(lab)}
    lab = np.array([first[int(c)] for c in lab])                   # a group is named by its first county
    n = {c: int((lab == c).sum()) for c in first.values()}
    s = {c: float(L[lab == c].sum()) for c in n}
    adj = {c: set() for c in n}
    for i, ns in enumerate(nbr):
        for j in ns:
            if lab[i] != lab[j]:
                adj[int(lab[i])].add(int(lab[j]))
                adj[int(lab[j])].add(int(lab[i]))
    price = (lambda a, b: ward_cost(n[a], s[a], n[b], s[b])) if cost is None else cost
    C = {(a, b): price(a, b) for a in adj for b in adj[a] if a < b}
    while C:
        small = [c for c in n if n[c] < m]
        if small:
            sm = set(small)
            pool = [(v, p) for p, v in C.items() if p[0] in sm or p[1] in sm]
        elif len(n) > k:
            pool = [(v, p) for p, v in C.items()]
        else:
            break
        if not pool:
            break
        a, b = min(pool)[1]                                        # a < b: the merged group keeps the name a
        lab[lab == b] = a
        n[a] += n.pop(b)
        s[a] += s.pop(b)
        for c in adj.pop(b):
            adj[c].discard(b)
            C.pop((min(b, c), max(b, c)), None)
            if c != a:
                adj[a].add(c)
                adj[c].add(a)
        for c in adj[a]:
            C[(min(a, c), max(a, c))] = price(a, c)
    return lab


def partition(L: np.ndarray, nbr: list[set[int]], k: int = MAX_REGIONS, m: int = MIN_COUNTIES,
              start: np.ndarray | None = None) -> np.ndarray:
    """Group label per county from the levels and the graph, starting from single counties (or from `start`)."""
    return merge(np.asarray(L, float), nbr, np.arange(len(L)) if start is None else start, k, m)


def between_share(L: np.ndarray, lab: np.ndarray) -> float:
    """Share of the between-county variance of L that lies between groups (eta squared, unweighted counties).
    # R: summary(lm(L ~ factor(lab)))$r.squared"""
    ok = np.isfinite(L)
    v, g = np.asarray(L)[ok], np.asarray(lab)[ok]
    tot = ((v - v.mean()) ** 2).sum()
    if not tot > 0:
        return np.nan
    within = sum(((v[g == c] - v[g == c].mean()) ** 2).sum() for c in np.unique(g))
    return float(1 - within / tot)


# =====================================================================================================================
# The suggestion
# =====================================================================================================================
@functools.lru_cache(maxsize=128)
def suggest(state: str, src: RegionSource) -> dict:
    """The suggested regions for one state and RegionSource: {"src", "assignment": {fips: "R1"}, "table", "notes", ...}.

    Regions are numbered by their mean level, R1 the highest. Counties with too few rates to have a level are left
    unassigned. When the default minimum (MIN_COUNTIES) leaves a single region, SMALLEST_REGION is tried; the returned
    "src" then has m = SMALLEST_REGION and lowered = True, and is the one to keep with the regions. Any other minimum is the
    user's choice and is not changed. Raises SuggestError, in plain words, when the state has fewer than 2m usable
    counties (no fallback), the metric is not published, or a single region is left. Treat the result as read-only (it is
    cached).
    # R: see suggest_regions() in the generated R script
    """
    if src.lowered:                                     # a source from an earlier suggestion or a record: the same rule again
        src = replace(src, m=MIN_COUNTIES, lowered=False, smallest=None)
    name, a, b = STATE_NAMES.get(state, state), *src.years
    if src.metric not in (*STIS, *HIV_MEASURES):
        raise SuggestError(f"Unknown measure {src.metric!r}.")
    if a > b:
        raise SuggestError(f"The selection window ends ({b}) before it starts ({a}).")
    if not 1 <= src.k <= len(REGIONS) or src.m < 1:
        raise SuggestError(f"Choose 1 to {len(REGIONS)} regions and a minimum size of at least 1.")
    fips = suggest_counties(state)
    if len(fips) < 2 * src.m:
        raise SuggestError(f"{name} has {len(fips)} {'county' if len(fips) == 1 else 'counties'}, too few for two "
                           f"regions of at least {src.m}. Paint the regions by hand"
                           + (f", or lower the minimum to {len(fips) // 2}." if len(fips) // 2 >= SMALLEST_REGION
                              else "."))
    rates = window_rates(state, src.metric, (a, b), fips)
    L = levels(rates)
    use = [f for f in fips if np.isfinite(L[f])]
    if len(use) < 2 * src.m:
        raise SuggestError(f"Only {len(use)} of {name}'s {len(fips)} counties have {LABEL[src.metric]} rates in at "
                           f"least half of {a}-{b}; two regions of at least {src.m} need {2 * src.m}.")
    nbr, bridges = county_graph(use)
    v = L[use].to_numpy()
    lab = partition(v, nbr, src.k, src.m)
    if len(set(lab.tolist())) < 2 and src.k > 1 and src.m == MIN_COUNTIES:
        lab, src = partition(v, nbr, src.k, SMALLEST_REGION), replace(src, m=SMALLEST_REGION, lowered=True)
    groups = sorted(set(lab.tolist()), key=lambda c: (-v[lab == c].mean(), c))
    if len(groups) < 2 and src.lowered:
        raise SuggestError(f"No split of {name}'s counties into two or more regions was found, with at least {MIN_COUNTIES} "
                           f"counties per region or with the lower minimum of {SMALLEST_REGION}, so there is no suggestion. "
                           f"The app does not go below {SMALLEST_REGION}, because a region with fewer counties gets no "
                           "interval. Paint the regions by hand, or run the state as one region: choose R1 at left, then "
                           "press Clear and Fill unassigned.")
    if len(groups) < 2 and src.k > 1:
        raise SuggestError(f"Merging {name}'s counties until every region has at least {src.m} leaves a single region. "
                           + ("Lower the minimum size or paint the regions by hand." if src.m > SMALLEST_REGION else
                              "Try another measure or window, or paint the regions by hand."))
    if src.lowered:
        src = replace(src, smallest=min(int((lab == c).sum()) for c in groups))
    rank = {c: REGIONS[i] for i, c in enumerate(groups)}
    assignment = {f: rank[int(c)] for f, c in zip(use, lab)}
    mean_rate = rates.mean(axis=1)
    table = pd.DataFrame([{"Region": r, "Counties": int((lab == c).sum()),
                           "Mean rate": float(mean_rate[[f for f in use if assignment[f] == r]].mean())}
                          for c, r in rank.items()])
    notes = []
    left = [f for f in fips if f not in assignment]
    if left:
        nm = data.county_names(state)
        notes.append(f"{len(left)} {'county has' if len(left) == 1 else 'counties have'} too few rates in the window and "
                     f"{'is' if len(left) == 1 else 'are'} left unassigned: {', '.join(nm.get(f, f) for f in left)}.")
    if bridges:
        nm = data.county_names(state)
        notes.append("Counties with no shared border were linked to the nearest one: "
                     + "; ".join(f"{nm.get(use[i], use[i])} and {nm.get(use[j], use[j])}" for i, j in bridges) + ".")
    if src.kind == "hiv":
        d = data.state_frame(state, "mid")
        n = int((d["is_bound"] & (d["disease"] == src.metric) & d["year"].between(a, b) & d["fips"].isin(use)).sum())
        if n:
            notes.append(f"{n:,} suppressed county-years (1 to 4 cases) were counted as {SUPPRESSED_CASES} cases, not "
                         "as zero.")
    return {"src": src, "assignment": assignment, "table": table, "notes": notes, "levels": L, "bridges": bridges,
            "share": between_share(v, lab)}


def mark(src: RegionSource | None, suggested: dict[str, str] | None, assignment: dict[str, str]) -> RegionSource | None:
    """`src` with `modified` saying whether the assignment in use still is the suggested one. `suggested` None means it
    is not known any more (a restored run whose regions had been changed): the source then stays modified.
    # R: src$modified <- !identical(assignment[order(names(assignment))], suggested[order(names(suggested))])"""
    if src is None:
        return None
    return replace(src, modified=suggested is None or dict(suggested) != dict(assignment))
