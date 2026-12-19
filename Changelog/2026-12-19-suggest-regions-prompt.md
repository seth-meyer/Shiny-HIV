# 2026-12-19: the prompt that commissioned "Suggest regions"

Seth's prompt of 2026-12-19, in its entirety and unedited. Branch `region-selector-sti`. What was done with it, and the
judgment calls it left open, are in `docs/DECISIONS.md` (D-86).

---

Build a "Suggest regions" assistant for the STI Index Regions tab, on a new branch.
Read CLAUDE.md, docs/PROGRESS.md and docs/DECISIONS.md first. Work in the phases
below and stop for my OK after each one. Do not merge or deploy.

== WHY WE ARE BUILDING THIS ==
(Adapt this section for the in-app help text and the user manual.)

The STI Index compares up to four regions within a state, so its results depend on
how the regions are drawn. Today a user paints counties by hand or starts from
clusters of county locations, which ignore disease rates. This tool offers a better
starting point. How regions are chosen also affects which results can be trusted.

Describing and testing are different goals. Grouping counties by HIV rate is a
reasonable way to describe where HIV burden is concentrated. But if those regions
are then used to estimate how HIV varies with STI rates, the same HIV data have both
drawn the regions and supplied the result. Each region then holds counties with
similar HIV rates, so little HIV variation is left for STI rates to explain. The
slope is pulled toward zero and its confidence interval is too narrow. This is
called selecting on the outcome.

A preliminary simulation on the Georgia and Wisconsin county maps, with a true slope
of 0.50, showed the size of the problem. With year effects only, regions drawn on HIV
rates gave average slopes of 0.34 and 0.30, and 95% intervals that contained the
truth only 59% and 58% of the time. Drawing them on earlier years of HIV data did not
help, because county rates change slowly. Regions drawn on STI rates or on fixed
geography gave slopes of 0.49 to 0.50. Adding county effects (TWFE) removed nearly
all of the bias, because it compares each county with itself over time.

So there are three sources of regions:
 1. Researcher-defined, such as service planning or health management areas, painted
    on the map. Best for research questions, if chosen before looking at the results.
 2. Suggested from STI rates (DEFAULT). STI is the explanatory variable, so this
    avoids selecting on the outcome. Still exploratory.
 3. Suggested from HIV rates. Useful for description. Year-effects slopes are
    unreliable here, so they carry a warning.

== METHOD ==
Use a graph of counties joined by shared borders, not images. No PyTorch and no new
dependencies.
 1. County level: the mean over the selection window of log1p(rate) minus the
    state-year mean. Use this one level, not the yearly path: TWFE protects against
    selection on stable levels, not on trends.
 2. Basins: each county points to its highest-level neighbour (queen adjacency,
    stif/spatial.py) until it reaches a peak. Counties sharing a peak form a basin.
 3. Merge adjacent basins at the lowest Ward cost until there are k <= 4 regions,
    each with at least m counties (default 5). Handle islands, disconnected
    counties, Connecticut's changed county units, and states too small for this
    (DC, DE, HI, RI).
Never treat a suppressed rate as zero. Propose a suppression rule in Phase 1.

== PHASE 1: DOES IT WORK? (script only) ==
For all states and metrics, build regions on early years and score them on later
years. Compare with (a) auto_regions k-means, (b) Ward clustering with contiguity
and the same minimum size, and (c) random contiguous partitions. Report between-
county variance explained, region sizes, and stability when one year is dropped.
If basins do not beat (b), say so and recommend (b).

== PHASE 2: IS THE RATIONALE RIGHT? (script only) ==
Repeat the simulation with the app's own estimators and inference. Compare regions
drawn on HIV, STI and fixed geography, under the year-effects and TWFE models.
Report bias and interval coverage, varying the number of counties, the persistence
of rates and the true slope. If the results contradict the rationale above, stop
and tell me; do not adjust the simulation to agree. Put the final numbers in the
user-facing text.

== PHASE 3: BUILD IT ==
Inputs
- The state comes from the app's state selector.
- Source of regions: "Paint my own", "Suggested from STI rates" (selected by
  default) and "Suggested from HIV rates".
- "Paint my own" uses the existing map and paint controls. Add only a short note
  recommending regions set by the research question before viewing results.
- Metric: chlamydia (default), gonorrhea or syphilis for STI; HIV diagnoses or HIV
  prevalence for HIV.
- Selection base year and end year, limited to years published for that metric.
  Label them "Selection window" so they are not confused with "Index base year".

Preview and carry forward
- Show the suggestion on a preview map with region sizes. It must not change the
  main regions until the user clicks "Use these regions", which fills the existing
  region map. Say that this replaces the current regions.
- Users can still repaint afterwards; the source is then recorded as "modified".
- The app's starting regions do not change. California keeps its preset.

Warnings
- All suggested regions, on screen and in reports: "Exploratory. These regions were
  suggested by an algorithm from [metric], [years]. They describe where rates are
  similar and are not evidence that the regions differ. For inference, use regions
  defined by your research question, such as service planning areas, and chosen
  before viewing results."
- HIV-based regions, also: "These regions were drawn using HIV rates, the outcome in
  the regressions. Slopes from the year-effects model are likely biased toward zero
  and their intervals and p-values are unreliable. Prefer the two-way fixed effects
  results."
- Put the HIV warning beside every year-effects slope, figure and table, in the app,
  the PDF and the exports. Show the TWFE results first for these regions.
- Keep these warnings if the regions are modified by hand. They clear only when the
  user clears the map or loads a different starting set.

Records and upkeep
- In stif/records.py, record the source, metric, window, k, m, method and whether
  the regions were modified. Add this block only when a suggestion was used, so
  existing configuration hashes do not change. Restoring a run must bring it back.
- Update methods.py with the derivation, the Python and R templates, the R
  equivalents in docstrings, the Rosetta, the README, the user manual and
  DECISIONS.md.
- Test contiguity, minimum size, small and island states, unchanged old hashes,
  restore, that nothing changes before "Use these regions" is clicked, and that the
  HIV warning appears wherever year-effects slopes do.

 Carry out phase 1, 2, 3. Copy this prompt into the changelog as it appears.
