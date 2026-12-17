# Shiny-HIV manual audit: the auditor's residual notes (R01–R06), 2026-12-17

Received from the auditor (ChatGPT) after the summary of 2026-12-17, against commit 5b0cba0. Logged under CLAUDE.md
rule 10: each note is answered and its fix proposed, and nothing is changed until Seth approves.

| ID | Note (short) | Checked against 5b0cba0 | Proposed fix |
|---|---|---|---|
| R01 | Methods M2 (METHODS.md line 54) still says the 1 / 2.5 / 4 settings "bracket the results", against A03 | Confirmed | Say they are scenarios: they bracket a rate or a mean of rates, not a slope or an index (A03) |
| R02 | M2 line 50: indexes and slopes are "linear in the counts". False when the base-year denominator is imputed (1/2(20/10 + 20/20) = 1.5, but 20/15 = 4/3) | Confirmed: the HIV index divides by the region's imputed 2019 rate | Remove the linearity claim; say each completed dataset's index and slope is computed first, then averaged (Rubin). Add a test that pins this order |
| R03 | M2 line 32 claims congeniality "with every analysis" because the model contains the analysis regressors (Meng 1994; Xie and Meng 2017) | Confirmed | Say the model includes the analyses' variables so it does not drop relations they use; claim no general congeniality |
| R04 | "Overlap makes at least one false rejection less likely, many more likely" is too strong; keep Markov and Holm | Confirmed in DECISIONS D-78 and the Response. The live manual (chapters 1 and 6) has the same claim: "a large count by chance is far more likely" | The joint distribution of the count depends on how the designs depend on each other; Markov and Holm hold whatever that is. DECISIONS gets a dated amendment, not an edit to D-78 |
| R05 | λ is labelled "imputed share"; it is the between-imputation share of the total variance | Confirmed in the D-80 table headings (app, PDF, report assets) and the manual's Q-DATA-12 | Rename to "between-imputation variance share (λ)", define it beside the table, and keep the share of county-years imputed as a separate measure |
| R06 | README: "anyone can rebuild from its configuration hash", and the reproduction passage (lines 144–149) lacks the A22 limits | Confirmed | A hash identifies a configuration record; rebuilding needs the data release and, under imputation, the bundled imputations; the R imputation path is deferred |

No note changes an estimator, a default or a number. No hash changes.

**Status (2026-12-17): all six fixed as proposed and released in 1.7.5 (D-83, Seth: "Fix and release").** R02 was
also checked numerically: in California the pooled county index equals the mean of the 6 completed-panel indexes,
and differs from the index of the mean counts (tests/test_imputation.py).
