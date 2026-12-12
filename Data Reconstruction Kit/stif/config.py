"""Paths, constants and labels shared by every module of shiny-hiv-app.py.

Nothing here reads data. Every other module imports its constants from this file, so a change of path,
default or label is made once.

# R: the equivalent is a config.R sourced at the top of every script (here::here() for the paths).
"""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------------------------------------------------
# Paths. APP_DIR is the project root (the folder that holds shiny-hiv-app.py).
# ---------------------------------------------------------------------------------------------------------------------
APP_DIR = Path(__file__).resolve().parents[1]
DATA_DIR = APP_DIR / "data"
ATLAS_PANEL = DATA_DIR / "atlas" / "atlas_county_panel.parquet"
ATLAS_MANIFEST = DATA_DIR / "atlas" / "atlas_manifest.csv"
POPULATION = DATA_DIR / "population" / "county_population.parquet"
STATE_POPULATION = DATA_DIR / "population" / "state_population.parquet"
GEO_COUNTIES = DATA_DIR / "geo" / "counties.geojson"
GEO_STATES = DATA_DIR / "geo" / "states.geojson"
COUNTY_INFO = DATA_DIR / "geo" / "county_info.parquet"
ADJACENCY = DATA_DIR / "geo" / "adjacency.parquet"
EHE_COUNTIES = DATA_DIR / "ehe" / "ehe_counties.parquet"
EHE_CBOS = DATA_DIR / "ehe" / "ehe_cbos.parquet"
EHE_TIERS = DATA_DIR / "ehe" / "ehe_state_tiers.parquet"
DEFAULT_REGIONS = DATA_DIR / "reference" / "default_regions.json"
WWW_DIR = APP_DIR / "www"
REPORTS_DIR = APP_DIR / "reports"
REPORT_LOG = REPORTS_DIR / "report_log.jsonl"
# The release, shown on screen and written into every PDF, record, Report Assets and code bundle (D-56). Bump it with
# each PROGRESS.md release; pyproject.toml carries the same number.
APP_VERSION = "1.6.0"
# Frozen: the version stamp inside every configuration hash (D-56). A release does not move a hash; a code change that
# alters the numbers of an existing configuration must add a hashed record key instead (the D-50 to D-55 rule). Change
# this only to retire every hash on purpose. 1.4.0 from v1.4.0 to v1.5.6; 1.6.0 since D-59, when data files are
# fingerprinted by content and the index records gain the two-way fixed-effects regressions (D-60).
# R: HASH_VERSION <- "1.6.0"
HASH_VERSION = "1.6.0"
# The data release this version reads in remote mode (DATA_MODE=remote; stif/data_access.py, data_release.json, D-62).
# A release is immutable: new data gets a new release name, pinned here; DATA_RELEASE overrides it for testing. Recorded
# in every report record (data_release, not hashed: the hash already fingerprints the bytes through data_versions).
# R: DATA_RELEASE <- Sys.getenv("DATA_RELEASE", "v1.0.0")
DATA_RELEASE = "v1.0.0"
# Report archive (reports/ + report_log.jsonl, the Report log tab and restore-by-hash): on for a local app. A shared
# public server sets SHINY_HIV_REPORT_ARCHIVE=off (docs/DEPLOYMENT.md): its disk is reset on restart and every visitor would
# see every other visitor's runs. Reports are still built and downloaded; they are just not kept on the server.
# R: REPORT_ARCHIVE <- !tolower(Sys.getenv("SHINY_HIV_REPORT_ARCHIVE", "on")) %in% c("off", "0", "false", "no")
REPORT_ARCHIVE = os.environ.get("SHINY_HIV_REPORT_ARCHIVE", "on").strip().lower() not in ("off", "0", "false", "no")

# ---------------------------------------------------------------------------------------------------------------------
# Geography: 50 states + DC (CDC surveillance scope; the HW5 and EHE dashboards use the same set).
# ---------------------------------------------------------------------------------------------------------------------
FIPS_TO_USPS = {
    "01": "AL", "02": "AK", "04": "AZ", "05": "AR", "06": "CA", "08": "CO", "09": "CT", "10": "DE", "11": "DC",
    "12": "FL", "13": "GA", "15": "HI", "16": "ID", "17": "IL", "18": "IN", "19": "IA", "20": "KS", "21": "KY",
    "22": "LA", "23": "ME", "24": "MD", "25": "MA", "26": "MI", "27": "MN", "28": "MS", "29": "MO", "30": "MT",
    "31": "NE", "32": "NV", "33": "NH", "34": "NJ", "35": "NM", "36": "NY", "37": "NC", "38": "ND", "39": "OH",
    "40": "OK", "41": "OR", "42": "PA", "44": "RI", "45": "SC", "46": "SD", "47": "TN", "48": "TX", "49": "UT",
    "50": "VT", "51": "VA", "53": "WA", "54": "WV", "55": "WI", "56": "WY",
}
USPS_TO_FIPS = {v: k for k, v in FIPS_TO_USPS.items()}
STATE_NAMES = {
    "AL": "Alabama", "AK": "Alaska", "AZ": "Arizona", "AR": "Arkansas", "CA": "California", "CO": "Colorado",
    "CT": "Connecticut", "DE": "Delaware", "DC": "District of Columbia", "FL": "Florida", "GA": "Georgia",
    "HI": "Hawaii", "ID": "Idaho", "IL": "Illinois", "IN": "Indiana", "IA": "Iowa", "KS": "Kansas",
    "KY": "Kentucky", "LA": "Louisiana", "ME": "Maine", "MD": "Maryland", "MA": "Massachusetts", "MI": "Michigan",
    "MN": "Minnesota", "MS": "Mississippi", "MO": "Missouri", "MT": "Montana", "NE": "Nebraska", "NV": "Nevada",
    "NH": "New Hampshire", "NJ": "New Jersey", "NM": "New Mexico", "NY": "New York", "NC": "North Carolina",
    "ND": "North Dakota", "OH": "Ohio", "OK": "Oklahoma", "OR": "Oregon", "PA": "Pennsylvania", "RI": "Rhode Island",
    "SC": "South Carolina", "SD": "South Dakota", "TN": "Tennessee", "TX": "Texas", "UT": "Utah", "VT": "Vermont",
    "VA": "Virginia", "WA": "Washington", "WV": "West Virginia", "WI": "Wisconsin", "WY": "Wyoming",
}

# ---------------------------------------------------------------------------------------------------------------------
# Measures. `key` is the value of the panel's `disease` column. HIV rates are per 100,000 aged 13+;
# STI rates are per 100,000 total population ("syphilis" = primary and secondary syphilis throughout).
# ---------------------------------------------------------------------------------------------------------------------
MEASURES = {
    "hiv_diagnoses": {"label": "HIV diagnoses", "short": "HIV", "code": "H", "denom": "age13"},
    "hiv_prevalence": {"label": "HIV prevalence", "short": "HIV prev.", "code": "P", "denom": "age13"},
    "chlamydia": {"label": "Chlamydia", "short": "Chlamydia", "code": "C", "denom": "total"},
    "gonorrhea": {"label": "Gonorrhea", "short": "Gonorrhea", "code": "G", "denom": "total"},
    "syphilis": {"label": "Syphilis (P&S)", "short": "Syphilis", "code": "S", "denom": "total"},
}
STIS = ("chlamydia", "gonorrhea", "syphilis")
HIV_MEASURES = ("hiv_diagnoses", "hiv_prevalence")
FORECAST_TARGETS = ("hiv_diagnoses", "chlamydia", "gonorrhea", "syphilis")      # the four HW5 targets
LABEL = {k: v["label"] for k, v in MEASURES.items()}
SHORT = {k: v["short"] for k, v in MEASURES.items()}

# ---------------------------------------------------------------------------------------------------------------------
# Observation status (TDA-EHE DECISIONS G0-8, adopted here: docs/DECISIONS.md D-03).
# ---------------------------------------------------------------------------------------------------------------------
STATUSES = ("positive", "zero", "suppressed", "not_available")
STATUS_LABEL = {"positive": "published, > 0", "zero": "published zero", "suppressed": "suppressed",
                "not_available": "not available"}
STATUS_COLOR = {"positive": "#2a78d6", "zero": "#eda100", "suppressed": "#e87ba4", "not_available": "#c3c2b7"}
# AtlasPlus HIV counts are published as 0 or >= 5, so "Data suppressed" means 1 <= y <= 4. STI "suppression" in the
# exports is whole-jurisdiction non-reporting (MD 2021, CT 2022, Kalawao HI), not small counts, so STI suppressed
# cells have no bounds and stay missing in every mode (DECISIONS D-04).
CENSOR_LO, CENSOR_HI = 1, 4
BOUNDED_MEASURES = HIV_MEASURES
SUPPRESSION_MODES = {
    "impute": "Multiply impute (negative binomial, Rubin's rules)",
    "exclude": "Exclude suppressed county-years",
    "lower": "Include at the lower bound (1 case)",
    "mid": "Include at the midpoint (2.5 cases)",
    "upper": "Include at the upper bound (4 cases)",
}
SUPPRESSION_CASES = {"lower": 1.0, "mid": 2.5, "upper": 4.0}
DEFAULT_MODE = "impute"          # DECISIONS D-44: multiple imputation is the default; "exclude" stays available
# Multiple imputation of suppressed HIV counts (stif/imputation.py; docs/METHODS.md M2): imputations per run, the
# data-augmentation burn-in, thinning and how often the dispersion's profile likelihood is refreshed, and how many
# imputations the predictive check uses (it refits a rolling model per year, so it is the slow part).
MI_IMPUTATIONS = 50
MI_BURN, MI_THIN, MI_REFRESH = 200, 4, 10
MI_PREDICTIVE = 10

# ---------------------------------------------------------------------------------------------------------------------
# Forecasting (HW5 defaults; docs/METHODS.md section F).
# ---------------------------------------------------------------------------------------------------------------------
LAGS = 5
CROSS_LAGS = 1
MIN_TRAIN_YEARS = 3
CV_FOLDS = 5
INTERVAL = 0.95
RIDGE_ALPHAS = np.logspace(-2, 4, 40)
SPARSE_ALPHAS = np.logspace(-5, 0, 40)
L1_RATIOS = (0.2, 0.5, 0.8)
MODELS = ("Ridge", "LASSO", "Elastic net")
NAIVE = "Naive (last value)"
SIZE_BINS = 4
MIN_BIN_ROWS = 30
TIE_TOLERANCE = 0.02
MIN_COUNTY_BACKTEST = 3
POOLS = {"state": "All counties in the state",
         "state_ring": "State + out-of-state neighbours (buffer ring)",
         "basket": "Selected counties only"}
WEIGHT_TYPES = {"queen": "Contiguity (Census county adjacency)",
                "knn": "k nearest neighbours (centroids)",
                "distance": "Inverse distance within a band"}

# ---------------------------------------------------------------------------------------------------------------------
# STI index (Paper STI Index v2; docs/METHODS.md section I).
# ---------------------------------------------------------------------------------------------------------------------
REGIONS = ("R1", "R2", "R3", "R4")
DEFAULT_BASE_YEAR = 2019
# The paper's configuration (DECISIONS D-71), applied by the "Paper regions (v2)" button and the starting assignment.
# data/reference/default_regions.json holds the regions of the R script R/STI_index_v2.r, which put Mono County
# (06051) in R3; the paper (v2.2, Table 5) puts it in R4. The JSON is part of the published data release and stays as
# it is (the R parity tests use it); this correction is applied on top of it.
PAPER_REGION_CHANGES = {"CA": {"06051": "R4"}}
# The paper's base years: the index base year, and the population source and year that weight the regions.
PAPER_BASE = {"CA": {"base_year": 2010, "pop_source": "atlas_13plus", "pop_year": 2010}}
HIV_YEARS = (2008, 2024)
STI_YEARS = (2000, 2023)
STI_FORECAST_FIT_START = 2015
WCB_DRAWS = 9999
PLACEBO_REPS, PLACEBO_DRAWS = 200, 199          # the paper used 1,000 x 399; see DECISIONS D-11
INFERENCE_METHODS = ("WCB", "CR2", "placebo")   # placebo: choose between WCB and CR2 by the placebo test
DEFAULT_INFERENCE = "CR2"                       # DECISIONS D-55 (was WCB, D-11): what impute mode, the default, uses
SEED = 20261101
# 2024 STI values (D-25, D-45): "ml" = Ridge / LASSO / elastic net fitted per region, the model with the lowest
# back-test error chosen per region and STI (default); "ols" = the paper's pooled OLS on the prior year.
STI_FORECAST_METHODS = {"ml": "Ridge, LASSO or elastic net, chosen per region by back-test",
                        "ols": "Pooled OLS on the prior year (paper v2)"}
DEFAULT_STI_FORECAST = "ml"
# Hang detection (stif/watchdog.py): a job with no progress for this many seconds is reported as hung.
HANG_SECONDS = 30
POP_SOURCES = {"atlas_total": "AtlasPlus-implied total population (2000-2023)",
               "atlas_13plus": "AtlasPlus-implied population aged 13+ (2008-2024)",
               "census2020": "2020 Census (PS21-2102 workbook)",
               "acs5": "ACS 5-year estimates (B01003)"}

# ---------------------------------------------------------------------------------------------------------------------
# Colours (dataviz reference palette shared with HW5, the EHE dashboard and TDA-EHE).
# ---------------------------------------------------------------------------------------------------------------------
INK, INK_SOFT, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#fcfcfb"
SEQ_BLUE = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
MODEL_COLORS = {"Ridge": "#2a78d6", "LASSO": "#eb6834", "Elastic net": "#1baf7a", NAIVE: "#77756f"}
SUPPRESSED_COLOR, NO_DATA_COLOR = "#b9b8b1", "#e1e0d9"
# One hue per region; ramps are light -> dark. Teal / amber / blue / wine stay apart under CVD (EHE dashboard).
REGION_COLORS = {"R1": "#44aa99", "R2": "#eda100", "R3": "#2a78d6", "R4": "#aa3377"}
REGION_RAMPS = {
    "R1": ["#e3f2f0", "#a2d4cc", "#44aa99", "#338073", "#22554c"],
    "R2": ["#fcf1d9", "#f6d080", "#eda100", "#b27900", "#765000"],
    "R3": ["#dfebf9", "#94bcea", "#2a78d6", "#205aa0", "#153c6b"],
    "R4": ["#f2e0eb", "#d499bb", "#aa3377", "#802659", "#551a3c"],
}
UNASSIGNED_COLOR = "#eeeeee"
