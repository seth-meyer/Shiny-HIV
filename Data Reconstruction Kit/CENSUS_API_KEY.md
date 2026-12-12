# Census API key (needed once, for the ACS population step)

`scripts/fetch_acs_population.py` (and `rebuild_all.py`, when ACS years are missing) calls the Census Data API for the
ACS 5-year county population, table B01003. That needs a free API key from the U.S. Census Bureau. Nothing else in
the kit needs a key: the boundary and adjacency files are plain downloads, AtlasPlus is a public website, and the EHE
extracts come from a public bucket.

## Get a key

1. Request one at **https://api.census.gov/data/key_signup.html** (organisation name and an email address; you agree
   to the Census Bureau's API terms of service).
2. The key arrives by email, with a link that activates it. Click the link: the key does not work until it is
   activated.

## Give it to the kit (either way; never both needed)

* An environment variable, for the current shell only:

  ```bash
  export CENSUS_API_KEY=your_key_here          # macOS / Linux
  $env:CENSUS_API_KEY = "your_key_here"        # Windows PowerShell
  ```

* Or a file `secrets.toml` in the kit folder (copy `secrets.toml.example` and edit it):

  ```toml
  CENSUS_API_KEY = "your_key_here"
  ```

The environment variable wins if both exist. `secrets.toml` is git-ignored: never commit it, paste the key into an
issue or a chat, or put it in a script. The kit's code reads the key only to build the request URL; it never prints
or writes it.

## Run

```bash
python scripts/fetch_acs_population.py 2010-2024
```

15 requests (one per ACS release, about 3,200 counties each); each year is saved as
`data/cache/acs/acs5_population_<year>.parquet` and never fetched again. The machine must be able to reach
`api.census.gov` (some sandboxed or institutional networks block it; the published data were fetched from an
ordinary home connection on 2026-11-18).

A key that is wrong or not yet activated makes the API answer with an HTML page instead of JSON, which shows up as a
JSON decoding error: check the activation email.
