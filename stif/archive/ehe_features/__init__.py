"""Archived: the Ending the HIV Epidemic (EHE) and PS21-2102 views, removed from the app in 2.0.0 (D-87). See README.md.

The two constants keep every configuration hash cited before 2.0.0 valid: reports.record_hash() puts them back inside the
hash, and nowhere else, so a record, a PDF and the app no longer name them.
# R: FINGERPRINTS <- c(ehe_counties.parquet = "sha256:...", ehe_cbos.parquet = "sha256:...")
"""
# SHA-256 of two files of data release v1.0.0 that the app read until 1.9.0. No result depended on them.
FINGERPRINTS = {
    "ehe_counties.parquet": "sha256:e773bcc6e13d56c986179ab16d0d5c28ad33c77a3871e755f86a23e53b375f6f",
    "ehe_cbos.parquet": "sha256:927b2f6ef94b4042dc33adc803a3025eecf5de4da46f5342fc61a7276f37b379",
}
CENSUS_LABEL = "2020 Census (PS21-2102 workbook)"          # config.POP_SOURCES["census2020"] until 1.9.0
