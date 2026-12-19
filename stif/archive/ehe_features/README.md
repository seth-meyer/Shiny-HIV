# EHE and PS21-2102 views (archived)

Removed from the app, its reports, the manual and the README in 2.0.0 (D-87, 2026-12-19, Seth's decision): the EHE county
typology map, the PS21-2102 directory of community-based organizations, four of the Population Dashboard's headline numbers,
the "EHE counties" column of the STI Index region table, two county buttons and the default selection of the Forecasts tab,
and a passage of the STI Index PDF. No index, regression or forecast used these data.

| Here | What it is |
|---|---|
| `__init__.py` | two file fingerprints and an old label, used only inside `reports.record_hash()`, so every hash cited before 2.0.0 still matches |
| `removed/` | the removed code and manual text, as text |

The data stay in the public data release v1.0.0 (`ehe/`, and the state columns of `population/state_population.parquet`),
which is immutable. The app no longer reads them. Version 1.9.0 (commit 8370fb7) is the last with these views.
