"""Report tables as numbers plus a display rule, so the same table can be printed by the PDF and rebuilt in R.

A report table is the numbers it shows (full precision, one column per quantity) and a list of display columns, each
saying how to turn those numbers into the printed cell. Python applies the rule to print the PDF's table; the Report
Assets (assets.py) write the numbers to CSV and the same rule as R code, so `tinytable` rebuilds the identical table
in Quarto (Typst, HTML or Word). tests/test_assets_and_figures.py checks that R prints exactly what Python prints.

Display kinds (all print "—" for a missing value unless said otherwise):
    ("text", src)                         the value as text ("" stays "")
    ("cell", src)                         the PDF's number rule: integers as is; |x| < 10 to 3 decimals, else 1, with
                                          thousands separators; booleans yes/no
    ("fixed", src, d)                     d decimals
    ("ci", est, lo, hi, d, na)            "est [lo, hi]"; "est (no CI)" without bounds; `na` when est is missing
    ("count", val, k, n, d)               "val" when k == n, else "val (k of n)"
    ("pair", a, b, d)                     "a / b"
    ("range", lo, hi)                     integers: "lo" or "lo-hi"
    ("coefse", est, se, p, d)             "est*** (se)": stars for p < 0.01 / 0.05 / 0.10; "est" without se (D-50)
    ("ftest", F, df1, df2, d)             "F (df1, df2)": df printed as integers, or to 1 decimal when not whole
A LongTable is the long form of a table whose cells differ row by row (the forecast report's model comparison): one
row per (row keys, column) with value, lo, hi, a per-cell format and optional text, widened for printing.

# R: the helpers in R_HELPERS are written to tables/_stif_tables.R; each table's chunk builds `out` and calls tt(out).
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

DASH = "—"


def _missing(v) -> bool:
    return v is None or (isinstance(v, (float, np.floating)) and math.isnan(v)) or v is pd.NA or v is pd.NaT


def fmt_cell(v) -> str:
    """The PDF's number rule (reports._fmt_cell)."""
    if _missing(v):
        return DASH
    if isinstance(v, (bool, np.bool_)):
        return "yes" if v else "no"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        if math.isinf(v):
            return "inf" if v > 0 else "-inf"
        return f"{v:,.3f}" if abs(v) < 10 else f"{v:,.1f}"
    return str(v)


def fmt_fixed(v, d: int) -> str:
    if _missing(v):
        return DASH
    if math.isinf(v):
        return "inf" if v > 0 else "-inf"
    return f"{v:.{d}f}"


def fmt_ci(est, lo, hi, d: int = 2, na: str = "no estimate") -> str:
    if _missing(est):
        return na
    if _missing(lo) or _missing(hi):
        return f"{est:.{d}f} (no CI)"
    return f"{est:.{d}f} [{fmt_fixed(lo, d)}, {fmt_fixed(hi, d)}]"


def fmt_count(v, k, n, d: int = 1) -> str:
    if _missing(v):
        return DASH
    if _missing(k) or _missing(n) or int(k) >= int(n):
        return f"{v:.{d}f}"
    return f"{v:.{d}f} ({int(k)} of {int(n)})"


def fmt_pair(a, b, d: int = 2) -> str:
    return f"{fmt_fixed(a, d)} / {fmt_fixed(b, d)}"


def fmt_range(lo, hi) -> str:
    if _missing(lo):
        return DASH
    return str(int(lo)) if _missing(hi) or int(lo) == int(hi) else f"{int(lo)}-{int(hi)}"


def stars(p) -> str:
    if _missing(p):
        return ""
    return "***" if p < 0.01 else "**" if p < 0.05 else "*" if p < 0.10 else ""


def fmt_coefse(est, se, p, d: int = 3) -> str:
    if _missing(est):
        return DASH
    if _missing(se):
        return f"{est:.{d}f}"
    return f"{est:.{d}f}{stars(p)} ({se:.{d}f})"


def _df(v) -> str:
    return str(int(round(v))) if abs(v - round(v)) < 1e-9 else f"{v:.1f}"


def fmt_ftest(F, df1, df2, d: int = 2) -> str:
    if _missing(F):
        return DASH
    if _missing(df1) or _missing(df2) or math.isinf(df2):
        return f"{F:.{d}f}"
    return f"{F:.{d}f} ({_df(df1)}, {_df(df2)})"


def long_cell(fmt: str, value, lo, hi, text) -> str:
    """One cell of a LongTable. fmt: f1, f3, pct0, int, g3, coef, interval1, text, blank."""
    if fmt == "blank":
        return ""
    if fmt == "text":
        return "" if _missing(text) else str(text)
    if fmt == "interval1":
        return f"{_comma(lo, 1)} – {_comma(hi, 1)}"
    if _missing(value):
        return DASH
    if fmt == "f1":
        return _comma(value, 1)
    if fmt == "f3":
        return _comma(value, 3)
    if fmt == "pct0":
        return f"{value * 100:,.0f}%"
    if fmt == "int":
        return str(int(value))
    if fmt == "g3":
        return f"{value:.3g}"
    if fmt == "coef":
        return "0" if abs(value) < 1e-10 else f"{value:+.3f}"
    raise ValueError(fmt)


def _comma(v, d: int) -> str:
    return DASH if _missing(v) else f"{v:,.{d}f}"


# ---------------------------------------------------------------------------------------------------------------------
# Table numbers carry 15 significant digits (D-51). A mean of rates published to one decimal can sit exactly on a
# rounding tie (122.95), and floating-point summation puts it a hair to one side (122.94999999999999); a 17-digit CSV
# string of that value is then read differently by R where `long double` is `double` (Apple Silicon: R_strtod
# accumulates the digits in long double, and 17 digits exceed 2^53), so R printed 123.0 where the PDF printed 122.9.
# At 15 significant digits every decimal string round-trips through a double, R parses it exactly on every platform,
# and the PDF, the CSV and R format the same number. 15 digits is far beyond any printed precision.
SIG_DIGITS = 15


def clean(df: pd.DataFrame) -> pd.DataFrame:
    """Float columns rounded to SIG_DIGITS significant digits (missing and infinite values kept)."""
    out = df.copy()
    for c in out.columns:
        if pd.api.types.is_float_dtype(out[c]):
            v = out[c].to_numpy(dtype=float, copy=True)
            ok = np.isfinite(v)
            v[ok] = [float(f"{x:.{SIG_DIGITS}g}") for x in v[ok]]
            out[c] = v
    return out


@dataclass
class NumTable:
    data: pd.DataFrame
    cols: list[tuple]

    def __post_init__(self):
        self.data = clean(self.data)

    @classmethod
    def auto(cls, df: pd.DataFrame) -> "NumTable":
        """A table that is already numbers and text: each column prints by the PDF's rule."""
        cols = []
        for c in df.columns:
            num = pd.api.types.is_numeric_dtype(df[c]) or pd.api.types.is_bool_dtype(df[c])
            cols.append((str(c), "cell", c) if num else (str(c), "text", c))
        return cls(df.reset_index(drop=True), cols)

    def text_sources(self) -> list[str]:
        return [c[2] for c in self.cols if c[1] == "text"]

    def display(self) -> pd.DataFrame:
        d, out = self.data, {}
        for name, kind, *a in self.cols:
            if kind == "text":
                out[name] = ["" if _missing(v) else str(v) for v in d[a[0]]]
            elif kind == "cell":
                out[name] = [fmt_cell(v) for v in d[a[0]]]
            elif kind == "fixed":
                out[name] = [fmt_fixed(v, a[1]) for v in d[a[0]]]
            elif kind == "ci":
                out[name] = [fmt_ci(e, lo, hi, a[3], a[4]) for e, lo, hi in zip(d[a[0]], d[a[1]], d[a[2]])]
            elif kind == "count":
                out[name] = [fmt_count(v, k, n, a[3]) for v, k, n in zip(d[a[0]], d[a[1]], d[a[2]])]
            elif kind == "pair":
                out[name] = [fmt_pair(x, y, a[2]) for x, y in zip(d[a[0]], d[a[1]])]
            elif kind == "range":
                out[name] = [fmt_range(x, y) for x, y in zip(d[a[0]], d[a[1]])]
            elif kind == "coefse":
                out[name] = [fmt_coefse(e, s, p, a[3]) for e, s, p in zip(d[a[0]], d[a[1]], d[a[2]])]
            elif kind == "ftest":
                out[name] = [fmt_ftest(f, x, y, a[3]) for f, x, y in zip(d[a[0]], d[a[1]], d[a[2]])]
            else:
                raise ValueError(kind)
        return pd.DataFrame(out, columns=[c[0] for c in self.cols])

    def r_code(self, csv: str) -> str:
        """R that reads the CSV into `d` and builds the printed table `out`."""
        q = lambda s: json.dumps(str(s), ensure_ascii=False)            # noqa: E731
        col = lambda s: f"d[[{q(s)}]]"                                   # noqa: E731
        txt = sorted({str(s) for s in self.text_sources()})
        lines = [f"d <- stif_read({q(csv)}, text = c({', '.join(q(s) for s in txt)}))", "out <- data.frame("]
        parts = []
        for name, kind, *a in self.cols:
            if kind == "text":
                e = f"stif_text({col(a[0])})"
            elif kind == "cell":
                e = f"stif_cell({col(a[0])})"
            elif kind == "fixed":
                e = f"stif_fixed({col(a[0])}, {a[1]})"
            elif kind == "ci":
                e = f"stif_ci({col(a[0])}, {col(a[1])}, {col(a[2])}, {a[3]}, {q(a[4])})"
            elif kind == "count":
                e = f"stif_count({col(a[0])}, {col(a[1])}, {col(a[2])}, {a[3]})"
            elif kind == "pair":
                e = f"stif_pair({col(a[0])}, {col(a[1])}, {a[2]})"
            elif kind == "range":
                e = f"stif_range({col(a[0])}, {col(a[1])})"
            elif kind == "coefse":
                e = f"stif_coefse({col(a[0])}, {col(a[1])}, {col(a[2])}, {a[3]})"
            elif kind == "ftest":
                e = f"stif_ftest({col(a[0])}, {col(a[1])}, {col(a[2])}, {a[3]})"
            parts.append(f"  {q(name)} = {e}")
        lines.append(",\n".join(parts) + ",\n  check.names = FALSE, stringsAsFactors = FALSE)")
        return "\n".join(lines)


@dataclass
class LongTable:
    data: pd.DataFrame                       # keys..., column, value, lo, hi, fmt, text
    keys: list[str]
    column: str = "column"
    order: list[str] = field(default_factory=list)   # printed column order (after the keys)

    def __post_init__(self):
        self.data = clean(self.data)

    def display(self) -> pd.DataFrame:
        d = self.data
        cells = [long_cell(f, v, lo, hi, t) for f, v, lo, hi, t in zip(d["fmt"], d["value"], d["lo"], d["hi"],
                                                                        d["text"])]
        d = d.assign(_cell=cells, _row=d.groupby(self.keys, sort=False).ngroup())
        w = d.pivot(index="_row", columns=self.column, values="_cell")
        keys = d.drop_duplicates("_row").set_index("_row")[self.keys]
        out = keys.join(w.reindex(columns=self.order)).reset_index(drop=True).fillna("")
        return out[[*self.keys, *self.order]]

    def r_code(self, csv: str) -> str:
        q = lambda s: json.dumps(str(s), ensure_ascii=False)            # noqa: E731
        return "\n".join([
            f"d <- stif_read({q(csv)}, text = c({', '.join(q(k) for k in [*self.keys, self.column, 'fmt', 'text'])}))",
            f"out <- stif_wide(d, keys = c({', '.join(q(k) for k in self.keys)}), column = {q(self.column)}, "
            f"order = c({', '.join(q(o) for o in self.order)}))"])


# ---------------------------------------------------------------------------------------------------------------------
R_HELPERS = r'''# Formatting helpers for the report tables (written by Shiny-HIV; mirrors stif/tables.py exactly).
# Each table's chunk in report.qmd reads its CSV (numbers at full precision) and prints with these rules.
DASH <- "—"

stif_read <- function(path, text = character(0)) {
  hdr <- names(utils::read.csv(path, nrows = 1, check.names = FALSE))
  cc <- setNames(rep("character", length(intersect(hdr, text))), intersect(hdr, text))
  d <- utils::read.csv(path, check.names = FALSE, colClasses = cc, na.strings = c("", "NA"), encoding = "UTF-8")
  for (k in setdiff(names(d), text)) if (is.logical(d[[k]]) && all(is.na(d[[k]]))) d[[k]] <- as.numeric(d[[k]])
  d                                       # an all-missing number column would otherwise read as logical
}

.num <- function(x, d, comma = FALSE) {
  out <- formatC(x, format = "f", digits = d, big.mark = if (comma) "," else "")
  out[is.infinite(x)] <- ifelse(x[is.infinite(x)] > 0, "inf", "-inf")
  out[is.na(x)] <- DASH
  out
}

stif_text <- function(x) { x <- as.character(x); x[is.na(x)] <- ""; x }

stif_cell <- function(x) {
  if (is.logical(x)) return(ifelse(is.na(x), DASH, ifelse(x, "yes", "no")))
  if (is.character(x)) { x[is.na(x)] <- DASH; return(x) }
  if (is.integer(x)) return(ifelse(is.na(x), DASH, as.character(x)))
  out <- .num(x, 1, TRUE)
  small <- !is.na(x) & abs(x) < 10
  out[small] <- .num(x[small], 3, TRUE)
  out
}

stif_fixed <- function(x, d) .num(x, d)

stif_ci <- function(est, lo, hi, d = 2, na = "no estimate") {
  out <- ifelse(is.na(lo) | is.na(hi), paste0(.num(est, d), " (no CI)"),
                paste0(.num(est, d), " [", .num(lo, d), ", ", .num(hi, d), "]"))
  out[is.na(est)] <- na
  out
}

stif_count <- function(v, k, n, d = 1) {
  out <- ifelse(is.na(k) | is.na(n) | k >= n, .num(v, d), paste0(.num(v, d), " (", k, " of ", n, ")"))
  out[is.na(v)] <- DASH
  out
}

stif_pair <- function(a, b, d = 2) paste0(.num(a, d), " / ", .num(b, d))

stif_range <- function(lo, hi) {
  out <- ifelse(is.na(hi) | lo == hi, as.character(lo), paste0(lo, "-", hi))
  out[is.na(lo)] <- DASH
  out
}

stif_stars <- function(p) ifelse(is.na(p), "", ifelse(p < 0.01, "***", ifelse(p < 0.05, "**",
                                                                    ifelse(p < 0.10, "*", ""))))

stif_coefse <- function(est, se, p, d = 3) {
  out <- ifelse(is.na(se), .num(est, d), paste0(.num(est, d), stif_stars(p), " (", .num(se, d), ")"))
  out[is.na(est)] <- DASH
  out
}

.stif_df <- function(v) ifelse(abs(v - round(v)) < 1e-9, sprintf("%d", as.integer(round(v))), sprintf("%.1f", v))

stif_ftest <- function(f, df1, df2, d = 2) {
  out <- ifelse(is.na(df1) | is.na(df2) | is.infinite(df2), .num(f, d),
                paste0(.num(f, d), " (", .stif_df(df1), ", ", .stif_df(df2), ")"))
  out[is.na(f)] <- DASH
  out
}

stif_long_cell <- function(fmt, value, lo, hi, text) {
  comma <- function(x, d) .num(x, d, TRUE)
  v <- value
  out <- rep(DASH, length(fmt))
  set <- function(i, s) out[i & !is.na(v)] <<- s[i & !is.na(v)]
  set(fmt == "f1", comma(v, 1))
  set(fmt == "f3", comma(v, 3))
  set(fmt == "pct0", paste0(formatC(v * 100, format = "f", digits = 0, big.mark = ","), "%"))
  set(fmt == "int", as.character(round(v)))
  set(fmt == "g3", formatC(v, format = "g", digits = 3))
  set(fmt == "coef", ifelse(abs(v) < 1e-10, "0", sprintf("%+.3f", v)))
  i <- fmt == "interval1"; out[i] <- paste0(comma(lo, 1), " – ", comma(hi, 1))[i]
  i <- fmt == "text"; out[i] <- ifelse(is.na(text), "", text)[i]
  out[fmt == "blank"] <- ""
  out
}

stif_wide <- function(d, keys, column, order) {
  d$cell <- stif_long_cell(d$fmt, d$value, d$lo, d$hi, d$text)
  rk <- do.call(paste, c(d[keys], sep = "\r"))
  rows <- unique(rk)
  out <- d[match(rows, rk), keys, drop = FALSE]
  for (o in order) {
    s <- d[d[[column]] == o, ]
    v <- s$cell[match(rows, do.call(paste, c(s[keys], sep = "\r")))]
    v[is.na(v)] <- ""
    out[[o]] <- v
  }
  rownames(out) <- NULL
  out
}
'''
