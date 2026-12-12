# Instructions for an LLM agent: export the CDC AtlasPlus county files

You are helping someone rebuild the Shiny-HIV data. Your job is to produce the CDC AtlasPlus county exports that
`scripts/build_atlas_panel.py` reads: **204 CSV files** (51 jurisdictions × 4 exports), saved in
`inputs/atlasplus/` of this kit and named exactly as below. Read this whole file before starting.

## What you need, and what you cannot do

* **There is no API.** CDC documents no API, bulk download or data.cdc.gov dataset for AtlasPlus county data
  (checked 2026-12-12). The only route is the web interface, through a browser you can operate (for example Claude in
  Chrome or another browser-automation tool) with permission to download files. You cannot do this from a shell
  alone: `curl` and `wget` cannot drive the interface.
* **No account or key is needed.** AtlasPlus is public. CDC asks that it be cited as: Centers for Disease Control and
  Prevention. NCHHSTP AtlasPlus. https://www.cdc.gov/nchhstp/about/atlasplus.html. Accessed [date].
* **Ask the person before you start downloading.** Tell them it is 204 CSV files (from about 1 KB for DC to about 630 KB
  for Texas; about 24 MB in all) from gis.cdc.gov, and where they will be saved. Their browser may ask them to allow multiple
  downloads from the site.
* The historical extract on the About page (`AtlasPlus_historic-data-extract_20250430_1.csv`) holds only indicators
  that AtlasPlus dropped in January 2025. It is not what the build uses; do not substitute it.

## The 204 exports

One export per jurisdiction (the 50 states and DC) for each of these four:

| CODE | Indicator(s) to tick, under the group shown | Years (to reproduce release v1.0.0) | Demographics |
|---|---|---|---|
| `HIV` | **HIV diagnoses** and **HIV prevalence**, both in the same export (group "HIV epidemiology") | 2008-2024 | Ages 13 years and older; All races/ethnicities; Both sexes; All transmission categories |
| `CL` | **Chlamydia** (group "STI") | 2000-2023 | defaults (the totals) |
| `GN` | **Gonorrhea** (group "STI") | 2000-2023 | defaults (the totals) |
| `SY` | **Primary and Secondary Syphilis** (group "STI"); *not* "Early Non-Primary, Non-Secondary Syphilis", "Unknown Duration or Late Syphilis" or "Congenital Syphilis" | 2000-2023 | defaults (the totals) |

**File name:** `AP <CODE> <ST> <YY0>-<YY1>.csv`, where ST is the USPS code and YY0/YY1 are the first and last year
in two digits: `AP HIV WI 08-24.csv`, `AP CL WI 00-23.csv`, `AP GN WI 00-23.csv`, `AP SY WI 00-23.csv`. Rename each
download to this name as soon as it arrives, before starting the next export, so files are never confused. The build
reads only files with this pattern.

**Jurisdictions (51):** AK AL AR AZ CA CO CT DC DE FL GA HI IA ID IL IN KS KY LA MA MD ME MI MN MO MS MT NC ND NE NH
NJ NM NV NY OH OK OR PA RI SC SD TN TX UT VA VT WA WI WV WY. Puerto Rico (PR) is optional: the build drops it.

**Years.** To reproduce the published data, use the years in the table. To update the data instead, choose
"Select all" on the Year step and name the file by the years it actually holds (on 2026-12-12 AtlasPlus already
offered provisional 2024 STI data, so an updated STI export would be `00-24`). The person decides which; ask if they
have not said. Note that AtlasPlus revises past years, so even the same years exported later can differ slightly from
the 2026-10-29 exports the release was built from.

## Step by step (one export)

The interface below is as observed on 2026-12-12. If the labels have changed, follow their meaning and tell the
person what differed.

1. Open the Tables tool: **https://gis.cdc.gov/grasp/nchhstpatlas/tables.html**. (From the overview page
   https://gis.cdc.gov/grasp/nchhstpatlas/main.html, click a topic under "Step 1" then **Tables** under "Step 2"; it
   opens the Tables tool, possibly in a new tab.) The tool is a four-step wizard: **1. Indicator**, **2. Geography**,
   **3. Year**, **4. Demographics**, with **Start over**, **Previous** and **Next** buttons, and a "Current selections"
   panel on the right that counts what is selected. Use that panel to check every step.
2. **1. Indicator.** Keep "Disease" selected. Tick the indicator(s) for this export (table above). Indicators marked
   `*` have county data. Click **Next**.
3. **2. Geography.** Choose the radio button **County**. A list of states appears (with "Select all states",
   "Select all states, US territories and freely associated states" and "Select all EHE Counties" above it). Tick the
   **one state** for this export: ticking the state selects all its counties (Alabama gives "Geography (67
   selected)"). Do not use the "Select all ..." options: the parser takes the state from the file name and drops rows
   of any other state. Click **Next**.
4. **3. Year.** Tick the years (table above), or **Select all** when updating. Check the count in "Current
   selections" (HIV 2008-2024 = 17 years; STI 2000-2023 = 24 years). Click **Next**.
5. **4. Demographics.** Leave every group on its total, which is the default: HIV "Ages 13 years and older",
   "All races/ethnicities", "Both sexes", "All transmission categories". (For the STIs the exports' titles read
   "All age groups" in place of "Ages 13 years and older"; this step was observed for HIV only.) Do not tick specific
   groups. Click **Create my table**.
6. **The table.** A "Loading data..." box appears, then a table with the columns Indicator | Year | Geography | Cases
   | Rate per 100,000, and a toolbar: **Group by**, **Arrange columns and rows**, **Cases** / **Rate** / **Both**,
   **Export**, **Underlying data**, **Go back**, **Start over**. Leave **Both** selected (the build needs cases and
   rates) and do not rearrange columns or rows.
7. **Export from this Result view** with **Export**. Do *not* export from **Underlying data**: that view adds State,
   County, Age Group, Race/Ethnicity, Sex and Transmission Category columns, which the parser would misread. If Export
   offers a choice of format, choose CSV. (Export itself was not clicked on 2026-12-12; the release's files are CSVs.)
8. Rename the download to `AP <CODE> <ST> <YY0>-<YY1>.csv` and move it into `inputs/atlasplus/`.
9. For the next state, **Go back** to the wizard (or **Start over**), change the state on step 2, and repeat.

Work through the exports in a fixed order (for example all `HIV` states, then `CL`, `GN`, `SY`) and keep a checklist
so you can resume after an interruption.

## What a correct file looks like

```
"Date Printed: Friday, October 30, 2026 1:31:25 AM"
Title: "HIV diagnoses | HIV prevalence | 2008 | 2009 | ... | 2024 | Adams County, WI | ... | Wood County, WI | All races/ethnicities | Both sexes | Ages 13 years and older | All transmission categories""
Footnote(s): ...

Indicator,Year,Geography,FIPS,Cases,Rate per 100000
"HIV diagnoses","2024","Adams County, WI","55001","0","0.0"
"HIV prevalence","2024","Adams County, WI","55001","29","148.4"
"HIV diagnoses","2024","Ashland County, WI","55003","Data suppressed","Data suppressed"
```

* The Title line lists the indicator(s), the years, every county as "<Name> County, <ST>", and the four demographic
  totals. The STI files end "... | All races/ethnicities | Both sexes | All age groups | All transmission categories".
* "Data suppressed" and "Data not available" appear as text in the Cases and Rate columns. Never edit or "clean" a
  file: the parser keeps these flags (they mean different things) and must never see them as zeros.
* Known quirks the parser already handles: DC has one row per indicator-year with no Geography/FIPS columns; Alabama's
  HIV export has a header without "FIPS" over rows that include it; 2020 is labelled "2020 (COVID-19 Pandemic)";
  numbers can have thousands separators ("13,255"). Alaska's county HIV values are all suppressed; that is correct.
* County counts in the release's exports (per state, the same for every measure except Alaska): AK 34 (HIV 31),
  AL 67, AR 75, AZ 15, CA 58, CO 64, CT 17 (8 legacy counties + 9 planning regions), DC 1, DE 3, FL 67, GA 159,
  HI 5, IA 99, ID 44, IL 102, IN 92, KS 105, KY 120, LA 64, MA 14, MD 24, ME 16, MI 83, MN 87, MO 115, MS 82, MT 56,
  NC 100, ND 53, NE 93, NH 10, NJ 21, NM 33, NV 17, NY 62, OH 88, OK 77, OR 36, PA 67, RI 5, SC 46, SD 66, TN 95,
  TX 254, UT 29, VA 133, VT 14, WA 39, WI 72, WV 55, WY 23.

## Check your work

From the kit folder (with its Python environment; README.md, step 0):

```bash
python scripts/check_atlasplus_exports.py --missing   # which of the 204 exports are still missing
python scripts/check_atlasplus_exports.py             # every file: name, layout, filters, indicators, years, rows
```

The second command must end with "204 of 204 required ... present" and "files with errors: 0". Fix any file it
reports (usually by exporting it again) before the person runs `scripts/rebuild_all.py`. Then report to the person:
how many files, the date of the exports, the years chosen, and anything in the interface that differed from these
instructions.
