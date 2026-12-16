#!/usr/bin/env python3
"""Reproducible Scientific Statistical Analysis & Interpretation Engine.

Supports CSV/TSV/JSON/JSONL and read-only SQLite databases (?mode=ro).
Uses scipy/numpy automatically when available (scientific-python container) and
includes pure-Python stdlib mathematical implementations (regularized beta/gamma,
Student-t, F, chi-square, Fisher exact, Brown-Forsythe Levene, Welch ANOVA,
Kruskal-Wallis, Mann-Whitney, Wilcoxon, OLS + HC3 + Breusch-Pagan + VIF,
fixed-seed bootstrap CIs, Holm-Bonferroni & BH-FDR) so it never crashes on
minimal Python environments.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import random
import sqlite3
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

ENGINE_VERSION = "1.0.0"

try:
    import numpy as np  # type: ignore
    HAS_NUMPY = True
except ImportError:
    np = None  # type: ignore
    HAS_NUMPY = False

try:
    from scipy import stats as sp_stats  # type: ignore
    HAS_SCIPY = True
except ImportError:
    sp_stats = None  # type: ignore
    HAS_SCIPY = False

DEFAULT_MISSING_TOKENS = {
    "", "na", "n/a", "nan", "null", "none", "nr", "not reported",
    "not available", "missing", "-", "--", "—", "?", "nd", "n.d.",
}


# ---------------------------------------------------------------------------
# Pure-Python Exact Mathematical Special Functions & Distributions
# ---------------------------------------------------------------------------

def _betacf(a: float, b: float, x: float) -> float:
    maxit = 200
    eps = 3.0e-12
    fpmin = 1.0e-30
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, maxit + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def betainc_reg(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def gammainc_upper_reg(a: float, x: float) -> float:
    """Upper regularized incomplete gamma Q(a, x) = 1 - P(a, x)."""
    if x <= 0.0:
        return 1.0
    eps = 3.0e-12
    fpmin = 1.0e-30
    gln = math.lgamma(a)
    if x < a + 1.0:
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(300):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) < abs(total) * eps:
                break
        p_val = total * math.exp(-x + a * math.log(x) - gln)
        return max(0.0, min(1.0, 1.0 - p_val))
    b = x + 1.0 - a
    c = 1.0 / fpmin
    d = 1.0 / b
    h = d
    for i in range(1, 300):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < fpmin:
            d = fpmin
        c = b + an / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return max(0.0, min(1.0, math.exp(-x + a * math.log(x) - gln) * h))


def norm_cdf(z: float) -> float:
    return 0.5 * math.erfc(-z / math.sqrt(2.0))


def norm_sf_two_sided(z: float) -> float:
    return min(1.0, max(0.0, math.erfc(abs(z) / math.sqrt(2.0))))


def norm_ppf(p: float) -> float:
    """Acklam's inverse standard normal CDF (accurate to ~1e-9)."""
    if p <= 0.0:
        return -math.inf
    if p >= 1.0:
        return math.inf
    if p == 0.5:
        return 0.0
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00]
    plow, phigh = 0.02425, 1.0 - 0.02425
    if p < plow:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0)
    if p <= phigh:
        q = p - 0.5
        r = q * q
        return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1.0)
    q = math.sqrt(-2.0 * math.log(1.0 - p))
    return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0)


def t_sf_two_sided(t_stat: float, df: float, use_scipy: bool = True) -> float:
    if df <= 0 or not math.isfinite(t_stat):
        return math.nan
    if use_scipy and HAS_SCIPY:
        return float(2.0 * sp_stats.t.sf(abs(t_stat), df))
    x = df / (df + t_stat * t_stat)
    return min(1.0, max(0.0, betainc_reg(0.5 * df, 0.5, x)))


def t_crit_two_sided(alpha: float, df: float, use_scipy: bool = True) -> float:
    if df <= 0:
        return math.nan
    if use_scipy and HAS_SCIPY:
        return float(sp_stats.t.ppf(1.0 - alpha / 2.0, df))
    # Bisection on exact two-sided survival function
    lo, hi = 0.0, 1.0
    while t_sf_two_sided(hi, df, use_scipy=False) > alpha and hi < 1e6:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if t_sf_two_sided(mid, df, use_scipy=False) > alpha:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def f_sf(f_stat: float, df1: float, df2: float, use_scipy: bool = True) -> float:
    if df1 <= 0 or df2 <= 0 or f_stat < 0 or not math.isfinite(f_stat):
        return math.nan
    if f_stat == 0.0:
        return 1.0
    if use_scipy and HAS_SCIPY:
        return float(sp_stats.f.sf(f_stat, df1, df2))
    x = df2 / (df2 + df1 * f_stat)
    return min(1.0, max(0.0, betainc_reg(0.5 * df2, 0.5 * df1, x)))


def chi2_sf(stat: float, df: float, use_scipy: bool = True) -> float:
    if df <= 0 or stat < 0 or not math.isfinite(stat):
        return math.nan
    if stat == 0.0:
        return 1.0
    if use_scipy and HAS_SCIPY:
        return float(sp_stats.chi2.sf(stat, df))
    return gammainc_upper_reg(0.5 * df, 0.5 * stat)


# ---------------------------------------------------------------------------
# Basic Descriptive & Ranking Helpers
# ---------------------------------------------------------------------------

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def percentile_linear(sorted_vals: Sequence[float], q: float) -> float:
    n = len(sorted_vals)
    if n == 0:
        return math.nan
    if n == 1:
        return float(sorted_vals[0])
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return float(sorted_vals[lo])
    return float(sorted_vals[lo] + (pos - lo) * (sorted_vals[hi] - sorted_vals[lo]))


def rankdata_average(vals: Sequence[float]) -> Tuple[List[float], List[int]]:
    """Average ranks (1-based) and list of tie group sizes."""
    n = len(vals)
    indexed = sorted(enumerate(vals), key=lambda kv: kv[1])
    ranks = [0.0] * n
    ties: List[int] = []
    i = 0
    while i < n:
        j = i
        while j + 1 < n and indexed[j + 1][1] == indexed[i][1]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[indexed[k][0]] = avg_rank
        t_size = j - i + 1
        if t_size > 1:
            ties.append(t_size)
        i = j + 1
    return ranks, ties


def sample_mean(xs: Sequence[float]) -> float:
    return sum(xs) / len(xs) if xs else math.nan


def sample_var(xs: Sequence[float], ddof: int = 1) -> float:
    n = len(xs)
    if n <= ddof:
        return math.nan
    m = sum(xs) / n
    return sum((x - m) ** 2 for x in xs) / (n - ddof)


def sample_sd(xs: Sequence[float], ddof: int = 1) -> float:
    v = sample_var(xs, ddof=ddof)
    return math.sqrt(v) if math.isfinite(v) and v >= 0 else math.nan


def sample_skew_kurt(xs: Sequence[float]) -> Tuple[Optional[float], Optional[float]]:
    n = len(xs)
    if n < 3:
        return None, None
    m = sum(xs) / n
    m2 = sum((x - m) ** 2 for x in xs) / n
    if m2 <= 0:
        return 0.0, 0.0
    m3 = sum((x - m) ** 3 for x in xs) / n
    m4 = sum((x - m) ** 4 for x in xs) / n
    g1 = m3 / (m2 ** 1.5)
    # Adjusted Fisher-Pearson sample skewness
    skew = math.sqrt(n * (n - 1)) / (n - 2) * g1
    kurt = None
    if n >= 4:
        g2 = m4 / (m2 ** 2) - 3.0
        kurt = ((n - 1) / ((n - 2) * (n - 3))) * ((n + 1) * g2 + 6.0)
    return skew, kurt


def r6(x: Optional[float]) -> Optional[float]:
    if x is None or not math.isfinite(x):
        return None
    fx = float(x)
    if fx != 0.0 and abs(fx) < 1e-4:
        return float(f"{fx:.4e}")
    return round(fx, 6)


def compute_descriptive(vals: Sequence[float], n_total: int, unit: Optional[str], use_scipy: bool) -> Dict[str, Any]:
    n = len(vals)
    n_missing = max(0, n_total - n)
    if n == 0:
        return {
            "n_total": n_total, "n_valid": 0, "n_missing": n_missing,
            "missing_rate": round(n_missing / n_total, 6) if n_total > 0 else 0.0,
            "unit": unit, "all_null": True,
        }
    s = sorted(vals)
    m = sample_mean(s)
    sd = sample_sd(s) if n >= 2 else None
    se = (sd / math.sqrt(n)) if (sd is not None and n >= 2) else None
    ci_lo = ci_hi = None
    if se is not None and n >= 2:
        tc = t_crit_two_sided(0.05, n - 1, use_scipy=use_scipy)
        ci_lo = m - tc * se
        ci_hi = m + tc * se
    q1 = percentile_linear(s, 0.25)
    med = percentile_linear(s, 0.50)
    q3 = percentile_linear(s, 0.75)
    iqr = q3 - q1
    mad = percentile_linear(sorted(abs(x - med) for x in s), 0.50)
    skew, kurt = sample_skew_kurt(s)
    lo_fence, hi_fence = q1 - 1.5 * iqr, q3 + 1.5 * iqr
    iqr_out = sum(1 for x in s if iqr > 0 and (x < lo_fence or x > hi_fence))
    mad_out = sum(1 for x in s if mad > 0 and abs(0.67448975 * (x - med) / mad) > 3.5)

    return {
        "n_total": n_total,
        "n_valid": n,
        "n_missing": n_missing,
        "missing_rate": round(n_missing / n_total, 6) if n_total > 0 else 0.0,
        "unit": unit,
        "mean": r6(m),
        "sd": r6(sd),
        "se": r6(se),
        "ci95_mean": [r6(ci_lo), r6(ci_hi)] if ci_lo is not None else None,
        "median": r6(med),
        "q1": r6(q1),
        "q3": r6(q3),
        "iqr": r6(iqr),
        "min": r6(s[0]),
        "max": r6(s[-1]),
        "mad": r6(mad),
        "skewness": r6(skew),
        "excess_kurtosis": r6(kurt),
        "zero_variance": (sd == 0.0) if sd is not None else False,
        "iqr_outlier_count": iqr_out,
        "mad_outlier_count": mad_out,
        "exact_zero_count": sum(1 for x in s if x == 0.0),
    }


def filter_iqr_outliers(vals: Sequence[float], k: float = 1.5) -> List[float]:
    if len(vals) < 4:
        return list(vals)
    s = sorted(vals)
    q1 = percentile_linear(s, 0.25)
    q3 = percentile_linear(s, 0.75)
    iqr = q3 - q1
    if iqr <= 0:
        return list(vals)
    lo, hi = q1 - k * iqr, q3 + k * iqr
    return [x for x in vals if lo <= x <= hi]


# ---------------------------------------------------------------------------
# Assumption Tests
# ---------------------------------------------------------------------------

def test_normality(vals: Sequence[float], use_scipy: bool = True) -> Dict[str, Any]:
    n = len(vals)
    if n < 3:
        return {"test": "skipped_n_lt_3", "n": n, "statistic": None, "p_value": None, "normal_at_0_05": None, "note": "n < 3; normality cannot be tested."}
    sd = sample_sd(vals)
    if sd == 0.0:
        return {"test": "skipped_zero_variance", "n": n, "statistic": None, "p_value": None, "normal_at_0_05": False, "note": "Zero variance; constant values."}

    if use_scipy and HAS_SCIPY and n <= 5000:
        stat, p = sp_stats.shapiro(vals)
        return {
            "test": "shapiro_wilk",
            "n": n,
            "statistic": r6(float(stat)),
            "p_value": r6(float(p)),
            "normal_at_0_05": bool(p >= 0.05),
        }
    if use_scipy and HAS_SCIPY and n > 5000:
        stat, p = sp_stats.normaltest(vals)
        return {
            "test": "dagostino_pearson_k2",
            "n": n,
            "statistic": r6(float(stat)),
            "p_value": r6(float(p)),
            "normal_at_0_05": bool(p >= 0.05),
        }

    # Pure-stdlib fallback: Jarque-Bera / D'Agostino moment check
    skew, kurt = sample_skew_kurt(vals)
    if n >= 8 and skew is not None and kurt is not None:
        jb = (n / 6.0) * (skew ** 2 + 0.25 * (kurt ** 2))
        p = chi2_sf(jb, 2.0, use_scipy=False)
        return {
            "test": "jarque_bera_stdlib",
            "n": n,
            "statistic": r6(jb),
            "p_value": r6(p),
            "normal_at_0_05": bool(p >= 0.05),
            "note": "SciPy unavailable; used Jarque-Bera moment normality test.",
        }
    # Small sample (3 <= n < 8) without SciPy: conservative non-parametric preference if |skew| > 1.0
    is_norm = abs(skew or 0.0) <= 1.0
    return {
        "test": "small_sample_skewness_check_stdlib",
        "n": n,
        "statistic": r6(skew),
        "p_value": None,
        "normal_at_0_05": is_norm,
        "note": "n < 8 without SciPy; prefer non-parametric confirmation.",
    }


def test_levene_brown_forsythe(groups: List[List[float]], use_scipy: bool = True) -> Dict[str, Any]:
    k = len(groups)
    valid = [g for g in groups if len(g) >= 2]
    if len(valid) < 2:
        return {"test": "brown_forsythe_levene", "skipped": True, "note": "Need >= 2 groups with n >= 2."}
    if all(all(abs(x - percentile_linear(sorted(g), 0.50)) == 0.0 for x in g) for g in valid):
        return {"test": "brown_forsythe_levene", "statistic": None, "df1": len(valid) - 1, "df2": sum(len(g) for g in valid) - len(valid), "p_value": None, "equal_var_at_0_05": True, "note": "Zero within-group dispersion in all groups."}
    if use_scipy and HAS_SCIPY:
        stat, p = sp_stats.levene(*valid, center="median")
        if not math.isfinite(stat):
            return {"test": "brown_forsythe_levene", "statistic": None, "p_value": None, "equal_var_at_0_05": False, "note": "Degenerate zero dispersion within groups."}
        return {
            "test": "brown_forsythe_levene",
            "statistic": r6(float(stat)),
            "df1": len(valid) - 1,
            "df2": sum(len(g) for g in valid) - len(valid),
            "p_value": r6(float(p)),
            "equal_var_at_0_05": bool(p >= 0.05),
        }

    # Exact Brown-Forsythe Levene via one-way ANOVA on z_ij = |x_ij - median(x_i)|
    z_groups = []
    for g in valid:
        med = percentile_linear(sorted(g), 0.50)
        z_groups.append([abs(x - med) for x in g])
    n_tot = sum(len(z) for z in z_groups)
    grand_mean = sum(sum(z) for z in z_groups) / n_tot
    ss_b = sum(len(z) * (sample_mean(z) - grand_mean) ** 2 for z in z_groups)
    ss_w = sum(sum((v - sample_mean(z)) ** 2 for v in z) for z in z_groups)
    df1 = len(z_groups) - 1
    df2 = n_tot - len(z_groups)
    if ss_w == 0.0:
        return {"test": "brown_forsythe_levene", "statistic": None, "df1": df1, "df2": df2, "p_value": None, "equal_var_at_0_05": ss_b == 0.0, "note": "Zero within-group absolute deviation."}
    f_val = (ss_b / df1) / (ss_w / df2)
    p_val = f_sf(f_val, df1, df2, use_scipy=False)
    return {
        "test": "brown_forsythe_levene",
        "statistic": r6(f_val),
        "df1": df1,
        "df2": df2,
        "p_value": r6(p_val),
        "equal_var_at_0_05": bool(p_val >= 0.05),
    }


# ---------------------------------------------------------------------------
# Multiple Comparison Adjustments
# ---------------------------------------------------------------------------

def adjust_pvalues_holm(pvals: Sequence[float]) -> List[float]:
    m = len(pvals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [0.0] * m
    running_max = 0.0
    for rank_idx, orig_idx in enumerate(order):
        val = (m - rank_idx) * pvals[orig_idx]
        running_max = max(running_max, val)
        adj[orig_idx] = min(1.0, running_max)
    return adj


def adjust_pvalues_bh(pvals: Sequence[float]) -> List[float]:
    m = len(pvals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvals[i], reverse=True)
    adj = [0.0] * m
    running_min = 1.0
    for rev_idx, orig_idx in enumerate(order):
        rank = m - rev_idx
        val = (m / rank) * pvals[orig_idx]
        running_min = min(running_min, val)
        adj[orig_idx] = min(1.0, running_min)
    return adj


# ---------------------------------------------------------------------------
# Inferential Tests & Effect Sizes
# ---------------------------------------------------------------------------

def cliffs_delta_and_hl(x: Sequence[float], y: Sequence[float]) -> Tuple[float, float]:
    """Compute Cliff's delta (P(X>Y) - P(X<Y)) and Hodges-Lehmann median shift."""
    nx, ny = len(x), len(y)
    # Fast O((nx+ny) log(nx+ny)) Cliff's delta via average ranks
    combined = list(x) + list(y)
    ranks, _ = rankdata_average(combined)
    r1 = sum(ranks[:nx])
    u1 = r1 - nx * (nx + 1) / 2.0
    delta = (2.0 * u1) / (nx * ny) - 1.0

    # Exact Hodges-Lehmann shift if pair count <= 250,000, else deterministic stride
    if nx * ny <= 250000:
        diffs = sorted(xi - yj for xi in x for yj in y)
        hl = percentile_linear(diffs, 0.50)
    else:
        rng = random.Random(42)
        sx = [rng.choice(x) for _ in range(500)]
        sy = [rng.choice(y) for _ in range(500)]
        hl = percentile_linear(sorted(a - b for a in sx for b in sy), 0.50)
    return delta, hl


def bootstrap_ci_two_sample(
    x: Sequence[float],
    y: Sequence[float],
    fn,
    n_boot: int,
    seed: int,
) -> Optional[List[Optional[float]]]:
    if len(x) < 2 or len(y) < 2 or n_boot < 100:
        return None
    rng = random.Random(seed)
    nx, ny = len(x), len(y)
    boots: List[float] = []
    for _ in range(n_boot):
        bx = [x[rng.randrange(nx)] for _ in range(nx)]
        by = [y[rng.randrange(ny)] for _ in range(ny)]
        val = fn(bx, by)
        if val is not None and math.isfinite(val):
            boots.append(val)
    if len(boots) < 50:
        return None
    boots.sort()
    return [r6(percentile_linear(boots, 0.025)), r6(percentile_linear(boots, 0.975))]


def hedges_g_two_sample(x: Sequence[float], y: Sequence[float]) -> Optional[float]:
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        return None
    vx, vy = sample_var(x), sample_var(y)
    df = nx + ny - 2
    sp2 = ((nx - 1) * vx + (ny - 1) * vy) / df
    if sp2 <= 0:
        return None
    d = (sample_mean(x) - sample_mean(y)) / math.sqrt(sp2)
    j = 1.0 - 3.0 / (4.0 * df - 1.0)
    return d * j


def welch_t_test(x: Sequence[float], y: Sequence[float], use_scipy: bool) -> Dict[str, Any]:
    nx, ny = len(x), len(y)
    mx, my = sample_mean(x), sample_mean(y)
    vx, vy = sample_var(x), sample_var(y)
    diff = mx - my
    se2 = vx / nx + vy / ny
    if se2 <= 0:
        return {"test": "welch_t", "statistic": None, "df": None, "p_value": None, "mean_diff": r6(diff), "ci95_mean_diff": [r6(diff), r6(diff)], "note": "Zero variance in both groups."}
    se = math.sqrt(se2)
    t_stat = diff / se
    df = (se2 ** 2) / (((vx / nx) ** 2) / (nx - 1) + ((vy / ny) ** 2) / (ny - 1))
    p_val = t_sf_two_sided(t_stat, df, use_scipy=use_scipy)
    tc = t_crit_two_sided(0.05, df, use_scipy=use_scipy)
    return {
        "test": "welch_t",
        "statistic": r6(t_stat),
        "df": r6(df),
        "p_value": r6(p_val),
        "mean_diff": r6(diff),
        "se_diff": r6(se),
        "ci95_mean_diff": [r6(diff - tc * se), r6(diff + tc * se)],
    }


def student_t_test(x: Sequence[float], y: Sequence[float], use_scipy: bool) -> Dict[str, Any]:
    nx, ny = len(x), len(y)
    mx, my = sample_mean(x), sample_mean(y)
    vx, vy = sample_var(x), sample_var(y)
    diff = mx - my
    df = nx + ny - 2
    sp2 = ((nx - 1) * vx + (ny - 1) * vy) / df
    if sp2 <= 0:
        return {"test": "student_t", "statistic": None, "df": df, "p_value": None, "mean_diff": r6(diff), "ci95_mean_diff": [r6(diff), r6(diff)], "note": "Zero pooled variance."}
    se = math.sqrt(sp2 * (1.0 / nx + 1.0 / ny))
    t_stat = diff / se
    p_val = t_sf_two_sided(t_stat, df, use_scipy=use_scipy)
    tc = t_crit_two_sided(0.05, df, use_scipy=use_scipy)
    return {
        "test": "student_t",
        "statistic": r6(t_stat),
        "df": df,
        "p_value": r6(p_val),
        "mean_diff": r6(diff),
        "se_diff": r6(se),
        "ci95_mean_diff": [r6(diff - tc * se), r6(diff + tc * se)],
    }


def mann_whitney_u_test(x: Sequence[float], y: Sequence[float], use_scipy: bool) -> Dict[str, Any]:
    nx, ny = len(x), len(y)
    if use_scipy and HAS_SCIPY:
        res = sp_stats.mannwhitneyu(x, y, alternative="two-sided")
        u_stat = float(res.statistic)
        p_val = float(res.pvalue)
    else:
        combined = list(x) + list(y)
        n = nx + ny
        ranks, ties = rankdata_average(combined)
        u1 = sum(ranks[:nx]) - nx * (nx + 1) / 2.0
        u_stat = u1
        mu = nx * ny / 2.0
        tie_corr = sum(t ** 3 - t for t in ties)
        var_u = (nx * ny / 12.0) * ((n + 1.0) - tie_corr / (n * (n - 1.0))) if n > 1 else 0.0
        if var_u <= 0:
            p_val = 1.0
        else:
            # Continuity correction
            z = (abs(u1 - mu) - 0.5) / math.sqrt(var_u)
            p_val = norm_sf_two_sided(max(0.0, z))
    delta, hl = cliffs_delta_and_hl(x, y)
    return {
        "test": "mann_whitney_u",
        "statistic_u": r6(u_stat),
        "p_value": r6(p_val),
        "cliffs_delta": r6(delta),
        "rank_biserial_r": r6(delta),
        "hodges_lehmann_shift": r6(hl),
    }


def analyze_two_group_independent(
    rows: List[Dict[str, Any]],
    cfg: Dict[str, Any],
    units: Dict[str, str],
    seed: int,
    n_boot: int,
    use_scipy: bool,
    exceptions: List[Dict[str, Any]],
) -> Dict[str, Any]:
    outcome = cfg["outcome"]
    group_col = cfg["group_col"]
    unit = units.get(outcome)
    by_grp: Dict[str, List[float]] = defaultdict(list)
    raw_counts: Counter[str] = Counter()
    for r in rows:
        g = r.get(group_col)
        if g is None or str(g).strip() == "":
            continue
        gs = str(g).strip()
        raw_counts[gs] += 1
        v = r.get(outcome)
        if isinstance(v, (int, float)) and math.isfinite(v):
            by_grp[gs].append(float(v))

    groups_order = cfg.get("groups") or sorted(raw_counts.keys())
    if len(groups_order) != 2:
        exceptions.append({
            "exception_type": "design_cardinality_mismatch",
            "analysis_id": cfg.get("id"),
            "detail": f"two_group_independent requires exactly 2 groups, found {len(groups_order)} ({groups_order}). Use multi_group_independent for k>=3.",
        })
        return {"id": cfg.get("id"), "type": "two_group_independent", "status": "blocked_design_mismatch", "groups_found": groups_order}

    g1, g2 = str(groups_order[0]), str(groups_order[1])
    x, y = by_grp[g1], by_grp[g2]
    desc = {
        g1: compute_descriptive(x, raw_counts[g1], unit, use_scipy),
        g2: compute_descriptive(y, raw_counts[g2], unit, use_scipy),
    }

    if len(x) < 2 or len(y) < 2:
        exceptions.append({
            "exception_type": "insufficient_sample_size",
            "analysis_id": cfg.get("id"),
            "detail": f"Group sizes ({g1}={len(x)}, {g2}={len(y)}) too small for inferential testing (need n>=2 per group).",
        })
        return {
            "id": cfg.get("id"), "type": "two_group_independent", "status": "insufficient_sample_size",
            "outcome": outcome, "unit": unit, "group_col": group_col, "groups": [g1, g2], "descriptive": desc,
        }

    norm1 = test_normality(x, use_scipy=use_scipy)
    norm2 = test_normality(y, use_scipy=use_scipy)
    lev = test_levene_brown_forsythe([x, y], use_scipy=use_scipy)
    zero_var = (sample_sd(x) == 0.0) or (sample_sd(y) == 0.0)
    if zero_var:
        exceptions.append({
            "exception_type": "zero_variance_group",
            "analysis_id": cfg.get("id"),
            "detail": f"At least one group in ({g1}, {g2}) has SD = 0.",
        })

    welch = welch_t_test(x, y, use_scipy=use_scipy)
    student = student_t_test(x, y, use_scipy=use_scipy)
    mwu = mann_whitney_u_test(x, y, use_scipy=use_scipy)

    both_normal = (norm1.get("normal_at_0_05") is True) and (norm2.get("normal_at_0_05") is True)
    equal_var = lev.get("equal_var_at_0_05") is True
    if zero_var or not both_normal:
        primary_choice = "mann_whitney_u"
        routing_reason = "Zero-variance group or non-normal distribution (normality p < 0.05 or n < 3); routed to Mann-Whitney U with Welch's t companion."
        primary = mwu
        companion = welch
    elif not equal_var:
        primary_choice = "welch_t"
        routing_reason = "Normality plausible in both groups, variance homogeneity rejected (Brown-Forsythe Levene p < 0.05); routed to Welch's t-test."
        primary = welch
        companion = mwu
    else:
        primary_choice = "welch_t" if not cfg.get("prefer_student_when_equal_var", False) else "student_t"
        routing_reason = "Normality and variance homogeneity plausible; routed to parametric t-test (Welch/Student agree closely) with Mann-Whitney U companion."
        primary = welch if primary_choice == "welch_t" else student
        companion = mwu

    g_val = hedges_g_two_sample(x, y)
    g_ci = bootstrap_ci_two_sample(x, y, hedges_g_two_sample, min(n_boot, 1000), seed) if g_val is not None else None
    delta_ci = bootstrap_ci_two_sample(x, y, lambda a, b: cliffs_delta_and_hl(a, b)[0], min(n_boot, 800), seed + 1)
    hl_ci = bootstrap_ci_two_sample(x, y, lambda a, b: cliffs_delta_and_hl(a, b)[1], min(n_boot, 600), seed + 2) if len(x) * len(y) <= 100000 else None

    # Outlier sensitivity analysis
    x_no_out, y_no_out = filter_iqr_outliers(x), filter_iqr_outliers(y)
    out_sens: Dict[str, Any] = {"outliers_removed": (len(x) - len(x_no_out)) + (len(y) - len(y_no_out))}
    if len(x_no_out) >= 2 and len(y_no_out) >= 2 and out_sens["outliers_removed"] > 0:
        sens_res = mann_whitney_u_test(x_no_out, y_no_out, use_scipy) if primary_choice == "mann_whitney_u" else welch_t_test(x_no_out, y_no_out, use_scipy)
        p_orig = primary.get("p_value")
        p_sens = sens_res.get("p_value")
        out_sens.update({
            "primary_test_without_iqr_outliers": sens_res,
            "conclusion_stable_at_0_05": (p_orig is not None and p_sens is not None and ((p_orig < 0.05) == (p_sens < 0.05))),
        })

    p_main = primary.get("p_value")
    sig_str = "statistically significant at alpha=0.05" if (p_main is not None and p_main < 0.05) else "not statistically significant at alpha=0.05"
    unit_lbl = f" {unit}" if unit else ""
    interp = (
        f"Comparing {outcome} ({g1} vs {g2}): primary test {primary_choice} yielded p={p_main} ({sig_str}). "
        f"Mean difference ({g1} - {g2}) = {welch['mean_diff']}{unit_lbl} (95% CI: {welch['ci95_mean_diff']}), "
        f"Hedges' g = {r6(g_val)} (95% CI: {g_ci}), Hodges-Lehmann shift = {mwu['hodges_lehmann_shift']}{unit_lbl}, "
        f"Cliff's delta = {mwu['cliffs_delta']} (95% CI: {delta_ci}). "
        f"Note: 95% CIs quantify parameter estimation uncertainty, not the range of individual observations; "
        f"statistical significance does not by itself establish practical/clinical importance or causation."
    )

    return {
        "id": cfg.get("id", f"two_group_{outcome}"),
        "type": "two_group_independent",
        "status": "completed",
        "outcome": outcome,
        "unit": unit,
        "group_col": group_col,
        "groups": [g1, g2],
        "direction_definition": f"{g1} minus {g2}",
        "descriptive": desc,
        "assumptions": {
            "normality": {g1: norm1, g2: norm2},
            "variance_homogeneity": lev,
            "zero_variance_detected": zero_var,
            "routing_reason": routing_reason,
        },
        "primary_method": primary_choice,
        "primary_test": primary,
        "companion_test": companion,
        "all_tests": {"welch_t": welch, "student_t": student, "mann_whitney_u": mwu},
        "effect_sizes": {
            "mean_diff": {"value": welch["mean_diff"], "unit": unit, "ci95": welch["ci95_mean_diff"], "direction": f"{g1} - {g2}"},
            "hedges_g": {"value": r6(g_val), "ci95": g_ci, "formula": "bias-corrected pooled-SD Hedges' g (J = 1 - 3/(4*df - 1))", "direction": f"{g1} - {g2}"},
            "hodges_lehmann_shift": {"value": mwu["hodges_lehmann_shift"], "unit": unit, "ci95": hl_ci, "direction": f"{g1} - {g2}"},
            "cliffs_delta": {"value": mwu["cliffs_delta"], "ci95": delta_ci, "formula": "P(X>Y) - P(X<Y)", "direction": f"{g1} > {g2}"},
        },
        "sensitivity": {"iqr_outliers": out_sens},
        "recommended_charts": [
            "Box/violin plot with jittered raw points and group mean + 95% CI overlay",
            "Group Q-Q plots for normality diagnostics",
            "Avoid bar-chart-of-means-only (dynamite plots) which hide distribution shape and outliers",
        ],
        "interpretation": interp,
        "limitations": [
            "Observational or cross-sectional group differences do not imply causation.",
            "95% confidence interval reflects parameter estimation uncertainty, not individual observation spread.",
        ],
    }


def analyze_two_group_paired(
    rows: List[Dict[str, Any]],
    cfg: Dict[str, Any],
    units: Dict[str, str],
    seed: int,
    n_boot: int,
    use_scipy: bool,
    exceptions: List[Dict[str, Any]],
) -> Dict[str, Any]:
    col_a, col_b = cfg["col_a"], cfg["col_b"]
    unit = units.get(col_a) or units.get(col_b)
    xa, xb, diffs = [], [], []
    dropped = 0
    for r in rows:
        va, vb = r.get(col_a), r.get(col_b)
        if isinstance(va, (int, float)) and isinstance(vb, (int, float)) and math.isfinite(va) and math.isfinite(vb):
            xa.append(float(va))
            xb.append(float(vb))
            diffs.append(float(va) - float(vb))
        else:
            dropped += 1

    n = len(diffs)
    desc = {
        col_a: compute_descriptive(xa, len(rows), unit, use_scipy),
        col_b: compute_descriptive(xb, len(rows), unit, use_scipy),
        "paired_diff": compute_descriptive(diffs, len(rows), unit, use_scipy),
    }
    if n < 2:
        exceptions.append({"exception_type": "insufficient_sample_size", "analysis_id": cfg.get("id"), "detail": f"Only {n} complete pairs."})
        return {"id": cfg.get("id"), "type": "two_group_paired", "status": "insufficient_sample_size", "n_pairs": n, "descriptive": desc}

    norm_d = test_normality(diffs, use_scipy=use_scipy)
    md = sample_mean(diffs)
    sd_d = sample_sd(diffs)
    se_d = sd_d / math.sqrt(n)
    df = n - 1
    if sd_d == 0.0:
        t_res = {"test": "paired_t", "statistic": None, "df": df, "p_value": None, "mean_diff": r6(md), "ci95_mean_diff": [r6(md), r6(md)], "note": "Zero variance in paired differences."}
        gz = None
    else:
        t_stat = md / se_d
        p_t = t_sf_two_sided(t_stat, df, use_scipy=use_scipy)
        tc = t_crit_two_sided(0.05, df, use_scipy=use_scipy)
        t_res = {"test": "paired_t", "statistic": r6(t_stat), "df": df, "p_value": r6(p_t), "mean_diff": r6(md), "ci95_mean_diff": [r6(md - tc * se_d), r6(md + tc * se_d)]}
        j = 1.0 - 3.0 / (4.0 * df - 1.0) if df > 1 else 1.0
        gz = (md / sd_d) * j

    # Wilcoxon signed-rank on non-zero differences
    nz = [d for d in diffs if d != 0.0]
    if not nz:
        w_res = {"test": "wilcoxon_signed_rank", "statistic": 0.0, "p_value": 1.0, "rank_biserial_r": 0.0, "note": "All paired differences are exactly zero."}
    elif use_scipy and HAS_SCIPY:
        wr = sp_stats.wilcoxon(nz, alternative="two-sided")
        abs_ranks, _ = rankdata_average([abs(d) for d in nz])
        w_pos = sum(rk for rk, d in zip(abs_ranks, nz) if d > 0)
        w_tot = len(nz) * (len(nz) + 1) / 2.0
        r_rb = (2.0 * w_pos / w_tot) - 1.0
        w_res = {"test": "wilcoxon_signed_rank", "statistic": r6(float(wr.statistic)), "p_value": r6(float(wr.pvalue)), "rank_biserial_r": r6(r_rb), "n_nonzero": len(nz)}
    else:
        abs_ranks, ties = rankdata_average([abs(d) for d in nz])
        w_pos = sum(rk for rk, d in zip(abs_ranks, nz) if d > 0)
        m_nz = len(nz)
        w_tot = m_nz * (m_nz + 1) / 2.0
        r_rb = (2.0 * w_pos / w_tot) - 1.0
        mu = w_tot / 2.0
        tie_term = sum(t ** 3 - t for t in ties) / 48.0
        var_w = m_nz * (m_nz + 1) * (2 * m_nz + 1) / 24.0 - tie_term
        p_w = norm_sf_two_sided(max(0.0, abs(w_pos - mu) - 0.5) / math.sqrt(var_w)) if var_w > 0 else 1.0
        w_res = {"test": "wilcoxon_signed_rank", "statistic": r6(min(w_pos, w_tot - w_pos)), "p_value": r6(p_w), "rank_biserial_r": r6(r_rb), "n_nonzero": m_nz}

    primary_choice = "paired_t" if (norm_d.get("normal_at_0_05") is True and sd_d > 0) else "wilcoxon_signed_rank"
    primary = t_res if primary_choice == "paired_t" else w_res
    companion = w_res if primary_choice == "paired_t" else t_res

    # Bootstrap CI on median paired diff
    rng = random.Random(seed)
    boot_meds = sorted(percentile_linear(sorted(diffs[rng.randrange(n)] for _ in range(n)), 0.50) for _ in range(min(n_boot, 1000)))
    med_ci = [r6(percentile_linear(boot_meds, 0.025)), r6(percentile_linear(boot_meds, 0.975))]

    return {
        "id": cfg.get("id", f"paired_{col_a}_vs_{col_b}"),
        "type": "two_group_paired",
        "status": "completed",
        "n_pairs_complete": n,
        "n_pairs_dropped_missing": dropped,
        "unit": unit,
        "direction_definition": f"{col_a} minus {col_b}",
        "descriptive": desc,
        "assumptions": {"paired_diff_normality": norm_d, "zero_variance_diff": sd_d == 0.0},
        "primary_method": primary_choice,
        "primary_test": primary,
        "companion_test": companion,
        "effect_sizes": {
            "mean_paired_diff": {"value": t_res["mean_diff"], "unit": unit, "ci95": t_res["ci95_mean_diff"]},
            "hedges_gz": {"value": r6(gz), "formula": "bias-corrected paired Cohen's dz"},
            "median_paired_diff": {"value": desc["paired_diff"]["median"], "unit": unit, "ci95": med_ci},
            "rank_biserial_r": {"value": w_res["rank_biserial_r"]},
        },
        "recommended_charts": ["Paired slopegraph (connected before/after points) + distribution of paired differences with 0 reference line"],
        "interpretation": (
            f"Paired comparison ({col_a} - {col_b}, n={n} complete pairs, {dropped} incomplete omitted): "
            f"primary {primary_choice} p={primary['p_value']}, mean diff={t_res['mean_diff']} (95% CI: {t_res['ci95_mean_diff']}), "
            f"Hedges' gz={r6(gz)}, rank-biserial r={w_res['rank_biserial_r']}. "
            f"95% CI reflects uncertainty of the mean paired difference, not individual change spread."
        ),
    }


def one_way_anova(groups: List[List[float]], use_scipy: bool) -> Dict[str, Any]:
    k = len(groups)
    n_tot = sum(len(g) for g in groups)
    grand_mean = sum(sum(g) for g in groups) / n_tot
    ss_b = sum(len(g) * (sample_mean(g) - grand_mean) ** 2 for g in groups)
    ss_w = sum(sum((x - sample_mean(g)) ** 2 for x in g) for g in groups)
    ss_t = ss_b + ss_w
    df1 = k - 1
    df2 = n_tot - k
    if ss_w == 0.0 or df2 <= 0:
        return {"test": "one_way_anova", "statistic_f": None, "df1": df1, "df2": df2, "p_value": None, "eta_squared": 1.0 if ss_b > 0 else 0.0, "omega_squared": None}
    ms_b = ss_b / df1
    ms_w = ss_w / df2
    f_val = ms_b / ms_w
    p_val = f_sf(f_val, df1, df2, use_scipy=use_scipy)
    eta2 = ss_b / ss_t if ss_t > 0 else 0.0
    omega2 = max(0.0, (ss_b - df1 * ms_w) / (ss_t + ms_w)) if (ss_t + ms_w) > 0 else 0.0
    return {
        "test": "one_way_anova",
        "statistic_f": r6(f_val),
        "df1": df1,
        "df2": df2,
        "p_value": r6(p_val),
        "eta_squared": r6(eta2),
        "omega_squared": r6(omega2),
    }


def welch_anova(groups: List[List[float]], use_scipy: bool) -> Dict[str, Any]:
    k = len(groups)
    if any(len(g) < 2 or sample_var(g) <= 0 for g in groups):
        return {"test": "welch_anova", "statistic_f": None, "df1": k - 1, "df2": None, "p_value": None, "note": "Requires n>=2 and non-zero variance in every group."}
    weights = [len(g) / sample_var(g) for g in groups]
    w_sum = sum(weights)
    means = [sample_mean(g) for g in groups]
    x_bar_w = sum(w * m for w, m in zip(weights, means)) / w_sum
    num = sum(w * (m - x_bar_w) ** 2 for w, m in zip(weights, means)) / (k - 1)
    lam = sum(((1.0 - w / w_sum) ** 2) / (len(g) - 1) for w, g in zip(weights, groups))
    denom = 1.0 + (2.0 * (k - 2) / (k * k - 1)) * lam
    f_val = num / denom
    df1 = k - 1
    df2 = (k * k - 1) / (3.0 * lam) if lam > 0 else math.inf
    p_val = f_sf(f_val, df1, df2, use_scipy=use_scipy)
    return {"test": "welch_anova", "statistic_f": r6(f_val), "df1": df1, "df2": r6(df2), "p_value": r6(p_val)}


def kruskal_wallis_test(groups: List[List[float]], use_scipy: bool) -> Dict[str, Any]:
    k = len(groups)
    n_tot = sum(len(g) for g in groups)
    combined = [x for g in groups for x in g]
    if len(set(combined)) <= 1:
        return {"test": "kruskal_wallis", "statistic_h": 0.0, "df": k - 1, "p_value": 1.0, "epsilon_squared": 0.0, "eta_h_squared": 0.0}
    if use_scipy and HAS_SCIPY:
        stat, p = sp_stats.kruskal(*groups)
        h_val, p_val = float(stat), float(p)
    else:
        ranks, ties = rankdata_average(combined)
        idx = 0
        sum_r2_n = 0.0
        for g in groups:
            ng = len(g)
            r_sum = sum(ranks[idx : idx + ng])
            sum_r2_n += (r_sum ** 2) / ng
            idx += ng
        h_raw = (12.0 / (n_tot * (n_tot + 1.0))) * sum_r2_n - 3.0 * (n_tot + 1.0)
        tie_denom = 1.0 - sum(t ** 3 - t for t in ties) / (n_tot ** 3 - n_tot) if n_tot > 1 else 1.0
        h_val = h_raw / tie_denom if tie_denom > 0 else h_raw
        p_val = chi2_sf(h_val, k - 1, use_scipy=False)
    eps2 = h_val / (n_tot - 1.0) if n_tot > 1 else 0.0
    eta_h2 = max(0.0, (h_val - k + 1.0) / (n_tot - k)) if n_tot > k else 0.0
    return {
        "test": "kruskal_wallis",
        "statistic_h": r6(h_val),
        "df": k - 1,
        "p_value": r6(p_val),
        "epsilon_squared": r6(eps2),
        "eta_h_squared": r6(eta_h2),
    }


def analyze_multi_group_independent(
    rows: List[Dict[str, Any]],
    cfg: Dict[str, Any],
    units: Dict[str, str],
    seed: int,
    n_boot: int,
    use_scipy: bool,
    exceptions: List[Dict[str, Any]],
) -> Dict[str, Any]:
    outcome = cfg["outcome"]
    group_col = cfg["group_col"]
    unit = units.get(outcome)
    by_grp: Dict[str, List[float]] = defaultdict(list)
    raw_counts: Counter[str] = Counter()
    for r in rows:
        g = r.get(group_col)
        if g is None or str(g).strip() == "":
            continue
        gs = str(g).strip()
        raw_counts[gs] += 1
        v = r.get(outcome)
        if isinstance(v, (int, float)) and math.isfinite(v):
            by_grp[gs].append(float(v))

    groups_order = [str(g) for g in (cfg.get("groups") or sorted(raw_counts.keys()))]
    if len(groups_order) == 2:
        return analyze_two_group_independent(rows, {**cfg, "groups": groups_order}, units, seed, n_boot, use_scipy, exceptions)
    if len(groups_order) < 2:
        exceptions.append({"exception_type": "insufficient_groups", "analysis_id": cfg.get("id"), "detail": f"Found {len(groups_order)} group(s)."})
        return {"id": cfg.get("id"), "type": "multi_group_independent", "status": "insufficient_groups", "groups": groups_order}

    desc = {g: compute_descriptive(by_grp[g], raw_counts[g], unit, use_scipy) for g in groups_order}
    valid_groups = [g for g in groups_order if len(by_grp[g]) >= 2]
    if len(valid_groups) < 2:
        exceptions.append({"exception_type": "insufficient_sample_size", "analysis_id": cfg.get("id"), "detail": "Fewer than 2 groups have n >= 2."})
        return {"id": cfg.get("id"), "type": "multi_group_independent", "status": "insufficient_sample_size", "descriptive": desc}

    g_lists = [by_grp[g] for g in valid_groups]
    normality = {g: test_normality(by_grp[g], use_scipy=use_scipy) for g in valid_groups}
    lev = test_levene_brown_forsythe(g_lists, use_scipy=use_scipy)
    any_zero_var = any(sample_sd(by_grp[g]) == 0.0 for g in valid_groups)
    if any_zero_var:
        exceptions.append({"exception_type": "zero_variance_group", "analysis_id": cfg.get("id"), "detail": "One or more groups have SD = 0."})

    anova_res = one_way_anova(g_lists, use_scipy=use_scipy)
    wanova_res = welch_anova(g_lists, use_scipy=use_scipy)
    kw_res = kruskal_wallis_test(g_lists, use_scipy=use_scipy)

    all_normal = all(normality[g].get("normal_at_0_05") is True for g in valid_groups)
    equal_var = lev.get("equal_var_at_0_05") is True

    if any_zero_var or not all_normal:
        primary_choice = "kruskal_wallis"
        routing_reason = "Non-normal distribution in >=1 group (or zero-variance group); routed to Kruskal-Wallis H test with Welch/One-way ANOVA companion."
        primary = kw_res
        companion = wanova_res if wanova_res.get("p_value") is not None else anova_res
    elif not equal_var:
        primary_choice = "welch_anova"
        routing_reason = "Normality plausible across groups, variance homogeneity rejected (Brown-Forsythe Levene p < 0.05); routed to Welch's ANOVA with Kruskal-Wallis companion."
        primary = wanova_res
        companion = kw_res
    else:
        primary_choice = "one_way_anova"
        routing_reason = "Normality and variance homogeneity plausible across all groups; routed to One-way ANOVA with Kruskal-Wallis companion."
        primary = anova_res
        companion = kw_res

    # Bootstrap 95% CI on omnibus effect size (omega_squared & eta_h_squared)
    rng = random.Random(seed)
    b_omega, b_etah = [], []
    for _ in range(min(n_boot, 600)):
        bg = [[g[rng.randrange(len(g))] for _ in range(len(g))] for g in g_lists]
        a_b = one_way_anova(bg, use_scipy=False)
        k_b = kruskal_wallis_test(bg, use_scipy=False)
        if a_b.get("omega_squared") is not None:
            b_omega.append(a_b["omega_squared"])
        if k_b.get("eta_h_squared") is not None:
            b_etah.append(k_b["eta_h_squared"])
    omega_ci = [r6(percentile_linear(sorted(b_omega), 0.025)), r6(percentile_linear(sorted(b_omega), 0.975))] if len(b_omega) >= 50 else None
    etah_ci = [r6(percentile_linear(sorted(b_etah), 0.025)), r6(percentile_linear(sorted(b_etah), 0.975))] if len(b_etah) >= 50 else None

    # Pairwise post-hoc with Holm-Bonferroni & BH-FDR
    pairs_raw: List[Dict[str, Any]] = []
    p_raw_list: List[float] = []
    for i in range(len(valid_groups)):
        for j in range(i + 1, len(valid_groups)):
            ga, gb = valid_groups[i], valid_groups[j]
            xa, xb = by_grp[ga], by_grp[gb]
            wt = welch_t_test(xa, xb, use_scipy=use_scipy)
            mw = mann_whitney_u_test(xa, xb, use_scipy=use_scipy)
            hg = hedges_g_two_sample(xa, xb)
            use_mw = (primary_choice == "kruskal_wallis") or (wt["p_value"] is None)
            p_raw = mw["p_value"] if use_mw else wt["p_value"]
            p_raw_list.append(1.0 if p_raw is None else float(p_raw))
            pairs_raw.append({
                "pair": f"{ga} vs {gb}",
                "direction": f"{ga} - {gb}",
                "method": "mann_whitney_u" if use_mw else "welch_t",
                "mean_diff": wt["mean_diff"],
                "ci95_mean_diff": wt["ci95_mean_diff"],
                "hedges_g": r6(hg),
                "hodges_lehmann_shift": mw["hodges_lehmann_shift"],
                "cliffs_delta": mw["cliffs_delta"],
                "p_raw": p_raw,
            })

    p_holm = adjust_pvalues_holm(p_raw_list)
    p_bh = adjust_pvalues_bh(p_raw_list)
    for idx, pr in enumerate(pairs_raw):
        pr["p_holm"] = r6(p_holm[idx])
        pr["p_bh_fdr"] = r6(p_bh[idx])
        pr["significant_holm_0_05"] = bool(p_holm[idx] < 0.05)

    # Outlier sensitivity analysis
    g_no_out = [filter_iqr_outliers(by_grp[g]) for g in valid_groups]
    n_out_rem = sum(len(by_grp[g]) - len(go) for g, go in zip(valid_groups, g_no_out))
    out_sens: Dict[str, Any] = {"outliers_removed": n_out_rem}
    if n_out_rem > 0 and all(len(go) >= 2 for go in g_no_out):
        s_om = kruskal_wallis_test(g_no_out, use_scipy) if primary_choice == "kruskal_wallis" else (welch_anova(g_no_out, use_scipy) if primary_choice == "welch_anova" else one_way_anova(g_no_out, use_scipy))
        out_sens.update({
            "omnibus_without_iqr_outliers": s_om,
            "conclusion_stable_at_0_05": (primary.get("p_value") is not None and s_om.get("p_value") is not None and ((primary["p_value"] < 0.05) == (s_om["p_value"] < 0.05))),
        })

    sig_pairs = [p["pair"] for p in pairs_raw if p["significant_holm_0_05"]]
    interp = (
        f"Multi-group comparison of {outcome} across {len(valid_groups)} groups ({', '.join(valid_groups)}): "
        f"primary omnibus test {primary_choice} yielded p={primary.get('p_value')}. "
        f"Omnibus effect sizes: omega^2={anova_res['omega_squared']} (95% bootstrap CI: {omega_ci}), "
        f"eta^2={anova_res['eta_squared']}, Kruskal-Wallis eta_H^2={kw_res['eta_h_squared']} (95% bootstrap CI: {etah_ci}). "
        f"After Holm-Bonferroni correction across {len(pairs_raw)} pairwise comparisons, "
        f"{len(sig_pairs)}/{len(pairs_raw)} pairs showed statistically significant differences at alpha=0.05 ({', '.join(sig_pairs) if sig_pairs else 'none'}). "
        f"Interpret pairwise magnitude via unit mean differences/Hodges-Lehmann shifts and Hedges' g/Cliff's delta; 95% CIs reflect parameter uncertainty, not individual spread."
    )

    return {
        "id": cfg.get("id", f"multi_group_{outcome}"),
        "type": "multi_group_independent",
        "status": "completed",
        "outcome": outcome,
        "unit": unit,
        "group_col": group_col,
        "groups": valid_groups,
        "descriptive": desc,
        "assumptions": {
            "normality_by_group": normality,
            "variance_homogeneity": lev,
            "zero_variance_detected": any_zero_var,
            "routing_reason": routing_reason,
        },
        "primary_method": primary_choice,
        "primary_test": primary,
        "companion_test": companion,
        "all_omnibus_tests": {"one_way_anova": anova_res, "welch_anova": wanova_res, "kruskal_wallis": kw_res},
        "effect_sizes": {
            "omega_squared": {"value": anova_res["omega_squared"], "ci95": omega_ci, "formula": "(SS_B - (k-1)*MS_W) / (SS_T + MS_W)"},
            "eta_squared": {"value": anova_res["eta_squared"], "formula": "SS_B / SS_T"},
            "eta_h_squared": {"value": kw_res["eta_h_squared"], "ci95": etah_ci, "formula": "(H - k + 1) / (N - k)"},
            "epsilon_squared": {"value": kw_res["epsilon_squared"], "formula": "H / (N - 1)"},
        },
        "pairwise_posthoc": {
            "multiple_comparison_methods": ["holm_bonferroni", "benjamini_hochberg_fdr"],
            "n_comparisons": len(pairs_raw),
            "pairs": pairs_raw,
        },
        "sensitivity": {"iqr_outliers": out_sens},
        "recommended_charts": [
            "Multi-group box/violin plot with jittered raw observations, mean + 95% CI error bars, and Holm-adjusted significance brackets",
            "Per-group Q-Q diagnostic grid",
        ],
        "interpretation": interp,
        "limitations": [
            "Omnibus significance indicates at least one group differs; inspect Holm-adjusted pairwise effect sizes and CIs.",
            "95% CIs quantify estimation uncertainty of group parameters, not individual value ranges.",
        ],
    }


def pearson_and_spearman(x: Sequence[float], y: Sequence[float], seed: int, n_boot: int, use_scipy: bool) -> Dict[str, Any]:
    n = len(x)
    if n < 3:
        return {"status": "insufficient_sample_size", "n": n}
    sx, sy = sample_sd(x), sample_sd(y)
    if sx == 0.0 or sy == 0.0:
        return {"status": "zero_variance", "n": n, "pearson_r": None, "spearman_rho": None, "note": "Zero variance in x or y."}

    mx, my = sample_mean(x), sample_mean(y)
    cov_xy = sum((a - mx) * (b - my) for a, b in zip(x, y)) / (n - 1)
    r = max(-1.0, min(1.0, cov_xy / (sx * sy)))
    df = n - 2
    if abs(r) >= 1.0 - 1e-15:
        p_r = 0.0
        r_ci = [r6(r), r6(r)]
    else:
        t_r = r * math.sqrt(df / (1.0 - r * r))
        p_r = t_sf_two_sided(t_r, df, use_scipy=use_scipy)
        if n > 3:
            z = 0.5 * math.log((1.0 + r) / (1.0 - r))
            se_z = 1.0 / math.sqrt(n - 3)
            z_lo, z_hi = z - 1.95996398454 * se_z, z + 1.95996398454 * se_z
            r_ci = [r6(math.tanh(z_lo)), r6(math.tanh(z_hi))]
        else:
            r_ci = None

    rx, _ = rankdata_average(x)
    ry, _ = rankdata_average(y)
    srx, sry = sample_sd(rx), sample_sd(ry)
    if srx == 0.0 or sry == 0.0:
        rho, p_rho, rho_ci = None, None, None
    else:
        mrx, mry = sample_mean(rx), sample_mean(ry)
        rho = max(-1.0, min(1.0, (sum((a - mrx) * (b - mry) for a, b in zip(rx, ry)) / (n - 1)) / (srx * sry)))
        if use_scipy and HAS_SCIPY:
            sr = sp_stats.spearmanr(x, y)
            rho, p_rho = float(sr.statistic), float(sr.pvalue)
        else:
            p_rho = 0.0 if abs(rho) >= 1.0 - 1e-15 else t_sf_two_sided(rho * math.sqrt(df / (1.0 - rho * rho)), df, use_scipy=False)
        # Bootstrap 95% CI on Spearman rho
        rng = random.Random(seed)
        boots = []
        for _ in range(min(n_boot, 600)):
            idxs = [rng.randrange(n) for _ in range(n)]
            bx = [x[i] for i in idxs]
            by = [y[i] for i in idxs]
            brx, _ = rankdata_average(bx)
            bry, _ = rankdata_average(by)
            bsx, bsy = sample_sd(brx), sample_sd(bry)
            if bsx > 0 and bsy > 0:
                bmx, bmy = sample_mean(brx), sample_mean(bry)
                boots.append((sum((a - bmx) * (b - bmy) for a, b in zip(brx, bry)) / (n - 1)) / (bsx * bsy))
        rho_ci = [r6(percentile_linear(sorted(boots), 0.025)), r6(percentile_linear(sorted(boots), 0.975))] if len(boots) >= 50 else None

    tau_b = None
    if use_scipy and HAS_SCIPY:
        kt = sp_stats.kendalltau(x, y)
        tau_b = r6(float(kt.statistic))

    div_flag = (rho is not None) and (abs(r - rho) > 0.15)
    return {
        "status": "completed",
        "n": n,
        "df": df,
        "pearson_r": r6(r),
        "pearson_r_squared": r6(r * r),
        "pearson_p": r6(p_r),
        "pearson_ci95": r_ci,
        "spearman_rho": r6(rho),
        "spearman_p": r6(p_rho),
        "spearman_ci95": rho_ci,
        "kendall_tau_b": tau_b,
        "nonlinearity_or_outlier_divergence_flag": div_flag,
    }


def analyze_correlations(
    rows: List[Dict[str, Any]],
    cfg: Dict[str, Any],
    units: Dict[str, str],
    seed: int,
    n_boot: int,
    use_scipy: bool,
    exceptions: List[Dict[str, Any]],
) -> Dict[str, Any]:
    outcome = cfg["outcome"]
    predictors = cfg["predictors"]
    pairs_out: List[Dict[str, Any]] = []
    p_raw_list: List[float] = []
    for idx, pred in enumerate(predictors):
        xs, ys = [], []
        for r in rows:
            vx, vy = r.get(pred), r.get(outcome)
            if isinstance(vx, (int, float)) and isinstance(vy, (int, float)) and math.isfinite(vx) and math.isfinite(vy):
                xs.append(float(vx))
                ys.append(float(vy))
        norm_x = test_normality(xs, use_scipy=use_scipy)
        norm_y = test_normality(ys, use_scipy=use_scipy)
        res = pearson_and_spearman(xs, ys, seed + idx * 17, n_boot, use_scipy)
        both_norm = (norm_x.get("normal_at_0_05") is True) and (norm_y.get("normal_at_0_05") is True)
        use_spearman = (not both_norm) or bool(res.get("nonlinearity_or_outlier_divergence_flag"))
        primary_m = "spearman" if use_spearman else "pearson"
        p_raw = res.get("spearman_p") if use_spearman else res.get("pearson_p")
        if res.get("status") != "completed":
            exceptions.append({"exception_type": res.get("status", "correlation_failed"), "analysis_id": cfg.get("id"), "predictor": pred, "outcome": outcome})
        p_raw_list.append(1.0 if p_raw is None else float(p_raw))
        pairs_out.append({
            "predictor": pred,
            "predictor_unit": units.get(pred),
            "outcome": outcome,
            "outcome_unit": units.get(outcome),
            "assumptions": {"normality_x": norm_x, "normality_y": norm_y},
            "primary_method": primary_m,
            "p_raw": p_raw,
            **res,
        })

    if len(pairs_out) > 1:
        ph = adjust_pvalues_holm(p_raw_list)
        pb = adjust_pvalues_bh(p_raw_list)
        for i, item in enumerate(pairs_out):
            item["p_holm"] = r6(ph[i])
            item["p_bh_fdr"] = r6(pb[i])
            item["significant_holm_0_05"] = bool(ph[i] < 0.05)

    return {
        "id": cfg.get("id", f"corr_{outcome}"),
        "type": "correlation",
        "status": "completed",
        "outcome": outcome,
        "multiple_comparison_applied": len(pairs_out) > 1,
        "results": pairs_out,
        "recommended_charts": [
            "Scatter plots with linear + LOESS/monotonic smooth and 95% confidence band",
            "Annotated correlation heatmap reporting both Pearson r and Spearman rho",
        ],
        "interpretation": (
            f"Evaluated {len(pairs_out)} predictor-outcome association(s) with {outcome}. "
            "Spearman rho is selected as primary whenever bivariate normality fails or |r - rho| > 0.15 indicates nonlinearity/outliers. "
            "Correlation measures association only and does not imply causation."
        ),
    }


# ---------------------------------------------------------------------------
# OLS Linear Regression with HC3 Robust SE, Breusch-Pagan & VIF
# ---------------------------------------------------------------------------

def _mat_mul(A: List[List[float]], B: List[List[float]]) -> List[List[float]]:
    rows_a, cols_a = len(A), len(A[0])
    cols_b = len(B[0])
    out = [[0.0] * cols_b for _ in range(rows_a)]
    for i in range(rows_a):
        ai = A[i]
        oi = out[i]
        for k in range(cols_a):
            aik = ai[k]
            if aik == 0.0:
                continue
            bk = B[k]
            for j in range(cols_b):
                oi[j] += aik * bk[j]
    return out


def _mat_transpose(A: List[List[float]]) -> List[List[float]]:
    return [list(col) for col in zip(*A)]


def _mat_invert(M: List[List[float]]) -> Optional[List[List[float]]]:
    n = len(M)
    aug = [list(M[i]) + [1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) < 1e-12:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        aug[col] = [v / div for v in aug[col]]
        for r in range(n):
            if r != col:
                fac = aug[r][col]
                if fac != 0.0:
                    aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def _fit_ols_core(X: List[List[float]], y: List[float]) -> Optional[Dict[str, Any]]:
    n = len(y)
    p = len(X[0])
    if n <= p:
        return None
    if HAS_NUMPY:
        Xn = np.asarray(X, dtype=float)
        yn = np.asarray(y, dtype=float)
        xtx = Xn.T @ Xn
        try:
            xtx_inv = np.linalg.inv(xtx)
        except np.linalg.LinAlgError:
            return None
        beta = xtx_inv @ (Xn.T @ yn)
        yhat = Xn @ beta
        resid = yn - yhat
        h_diag = np.einsum("ij,jk,ik->i", Xn, xtx_inv, Xn)
        ss_res = float(np.sum(resid ** 2))
        ss_tot = float(np.sum((yn - np.mean(yn)) ** 2))
        df_res = n - p
        mse = ss_res / df_res
        cov_cls = mse * xtx_inv
        # HC3 sandwich covariance
        denom = np.clip(1.0 - h_diag, 1e-6, None)
        w = (resid / denom) ** 2
        meat = (Xn.T * w) @ Xn
        cov_hc3 = xtx_inv @ meat @ xtx_inv
        return {
            "beta": beta.tolist(),
            "resid": resid.tolist(),
            "ss_res": ss_res,
            "ss_tot": ss_tot,
            "mse": mse,
            "se_cls": [math.sqrt(max(0.0, float(cov_cls[i, i]))) for i in range(p)],
            "se_hc3": [math.sqrt(max(0.0, float(cov_hc3[i, i]))) for i in range(p)],
        }

    Xt = _mat_transpose(X)
    XtX = _mat_mul(Xt, X)
    XtX_inv = _mat_invert(XtX)
    if XtX_inv is None:
        return None
    Xty = [[sum(Xt[i][k] * y[k] for k in range(n))] for i in range(p)]
    beta = [row[0] for row in _mat_mul(XtX_inv, Xty)]
    yhat = [sum(X[i][j] * beta[j] for j in range(p)) for i in range(n)]
    resid = [y[i] - yhat[i] for i in range(n)]
    y_mean = sum(y) / n
    ss_res = sum(e * e for e in resid)
    ss_tot = sum((yi - y_mean) ** 2 for yi in y)
    df_res = n - p
    mse = ss_res / df_res
    se_cls = [math.sqrt(max(0.0, mse * XtX_inv[j][j])) for j in range(p)]
    # Leverage & HC3
    w = []
    for i in range(n):
        xi = X[i]
        h_ii = sum(xi[a] * XtX_inv[a][b] * xi[b] for a in range(p) for b in range(p))
        denom = max(1e-6, 1.0 - h_ii)
        w.append((resid[i] / denom) ** 2)
    meat = [[sum(X[i][a] * w[i] * X[i][b] for i in range(n)) for b in range(p)] for a in range(p)]
    cov_hc3 = _mat_mul(_mat_mul(XtX_inv, meat), XtX_inv)
    se_hc3 = [math.sqrt(max(0.0, cov_hc3[j][j])) for j in range(p)]
    return {"beta": beta, "resid": resid, "ss_res": ss_res, "ss_tot": ss_tot, "mse": mse, "se_cls": se_cls, "se_hc3": se_hc3}


def analyze_ols_regression(
    rows: List[Dict[str, Any]],
    cfg: Dict[str, Any],
    units: Dict[str, str],
    use_scipy: bool,
    exceptions: List[Dict[str, Any]],
) -> Dict[str, Any]:
    outcome = cfg["outcome"]
    predictors = cfg["predictors"]
    X: List[List[float]] = []
    y: List[float] = []
    dropped = 0
    for r in rows:
        vy = r.get(outcome)
        vxs = [r.get(p) for p in predictors]
        if isinstance(vy, (int, float)) and math.isfinite(vy) and all(isinstance(v, (int, float)) and math.isfinite(v) for v in vxs):
            y.append(float(vy))
            X.append([1.0] + [float(v) for v in vxs])
        else:
            dropped += 1

    n = len(y)
    k = len(predictors)
    if n <= k + 2:
        exceptions.append({"exception_type": "insufficient_sample_size", "analysis_id": cfg.get("id"), "detail": f"n={n} insufficient for {k} predictors."})
        return {"id": cfg.get("id"), "type": "ols_regression", "status": "insufficient_sample_size", "n_complete": n}

    fit = _fit_ols_core(X, y)
    if fit is None:
        exceptions.append({"exception_type": "singular_design_matrix", "analysis_id": cfg.get("id"), "detail": "Perfect multicollinearity or zero-variance predictor."})
        return {"id": cfg.get("id"), "type": "ols_regression", "status": "singular_design_matrix"}

    df_model = k
    df_resid = n - k - 1
    r2 = 1.0 - (fit["ss_res"] / fit["ss_tot"]) if fit["ss_tot"] > 0 else 0.0
    adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / df_resid
    f_stat = ((fit["ss_tot"] - fit["ss_res"]) / df_model) / fit["mse"] if fit["mse"] > 0 else math.inf
    f_p = f_sf(f_stat, df_model, df_resid, use_scipy=use_scipy)
    tc = t_crit_two_sided(0.05, df_resid, use_scipy=use_scipy)

    # Residual diagnostics: normality + Breusch-Pagan heteroscedasticity
    res_norm = test_normality(fit["resid"], use_scipy=use_scipy)
    e2 = [e * e for e in fit["resid"]]
    bp_fit = _fit_ols_core(X, e2)
    bp_stat = bp_p = None
    heteroscedastic = False
    if bp_fit is not None and bp_fit["ss_tot"] > 0:
        bp_r2 = max(0.0, 1.0 - bp_fit["ss_res"] / bp_fit["ss_tot"])
        bp_stat = n * bp_r2
        bp_p = chi2_sf(bp_stat, k, use_scipy=use_scipy)
        heteroscedastic = bool(bp_p < 0.05)

    # VIF for k >= 2
    vifs: Dict[str, Optional[float]] = {}
    if k >= 2:
        for idx, pname in enumerate(predictors):
            yj = [row[idx + 1] for row in X]
            Xj = [[1.0] + [row[j + 1] for j in range(k) if j != idx] for row in X]
            vf = _fit_ols_core(Xj, yj)
            if vf is not None and vf["ss_tot"] > 0:
                rj2 = max(0.0, 1.0 - vf["ss_res"] / vf["ss_tot"])
                vifs[pname] = r6(1.0 / (1.0 - rj2)) if rj2 < 1.0 - 1e-12 else None
            else:
                vifs[pname] = None

    sd_y = sample_sd(y)
    names = ["(intercept)"] + list(predictors)
    coef_table = []
    for i, nm in enumerate(names):
        b = fit["beta"][i]
        sc, sh = fit["se_cls"][i], fit["se_hc3"][i]
        t_c = b / sc if sc > 0 else math.nan
        t_h = b / sh if sh > 0 else math.nan
        p_c = t_sf_two_sided(t_c, df_resid, use_scipy=use_scipy)
        p_h = t_sf_two_sided(t_h, df_resid, use_scipy=use_scipy)
        std_beta = None
        if i > 0 and sd_y > 0:
            sd_x = sample_sd([row[i] for row in X])
            std_beta = r6(b * sd_x / sd_y)
        coef_table.append({
            "term": nm,
            "estimate": r6(b),
            "unit_slope": f"{units.get(outcome, 'outcome')} per {units.get(nm, 'unit')}" if i > 0 else units.get(outcome),
            "standardized_beta": std_beta,
            "se_classical": r6(sc),
            "t_classical": r6(t_c),
            "p_classical": r6(p_c),
            "ci95_classical": [r6(b - tc * sc), r6(b + tc * sc)],
            "se_hc3": r6(sh),
            "t_hc3": r6(t_h),
            "p_hc3": r6(p_h),
            "ci95_hc3": [r6(b - tc * sh), r6(b + tc * sh)],
            "vif": vifs.get(nm),
        })

    se_rec = "HC3 heteroscedasticity-robust SEs (Breusch-Pagan p < 0.05)" if heteroscedastic else "Classical OLS SEs (HC3 reported alongside for robustness)"
    return {
        "id": cfg.get("id", f"ols_{outcome}"),
        "type": "ols_regression",
        "status": "completed",
        "outcome": outcome,
        "unit": units.get(outcome),
        "predictors": predictors,
        "n_complete": n,
        "n_dropped_missing": dropped,
        "model_fit": {
            "r_squared": r6(r2),
            "adjusted_r_squared": r6(adj_r2),
            "rmse": r6(math.sqrt(fit["ss_res"] / n)),
            "residual_se": r6(math.sqrt(fit["mse"])),
            "f_statistic": r6(f_stat),
            "df1": df_model,
            "df2": df_resid,
            "p_omnibus": r6(f_p),
        },
        "assumptions": {
            "residual_normality": res_norm,
            "breusch_pagan_heteroscedasticity": {"lm_statistic": r6(bp_stat), "df": k, "p_value": r6(bp_p), "heteroscedastic_at_0_05": heteroscedastic},
            "vif_multicollinearity": vifs,
            "recommended_se": se_rec,
        },
        "coefficients": coef_table,
        "recommended_charts": [
            "Residuals vs. Fitted scatter plot (check linearity and heteroscedasticity)",
            "Residual Q-Q plot and partial regression / component-plus-residual plots",
        ],
        "interpretation": (
            f"OLS regression of {outcome} on {', '.join(predictors)} (n={n}, {dropped} rows with missing values omitted): "
            f"R^2={r6(r2)}, Adjusted R^2={r6(adj_r2)}, F({df_model}, {df_resid})={r6(f_stat)}, p={r6(f_p)}. "
            f"Recommended inference: {se_rec}. Observational regression coefficients reflect conditional associations, not causal effects."
        ),
    }


# ---------------------------------------------------------------------------
# Categorical Contingency Table (Chi-square / Fisher Exact + Cramer's V + OR)
# ---------------------------------------------------------------------------

def _hypergeom_pmf(a: int, r1: int, r2: int, c1: int, n: int) -> float:
    return math.exp(
        math.lgamma(r1 + 1) - math.lgamma(a + 1) - math.lgamma(r1 - a + 1)
        + math.lgamma(r2 + 1) - math.lgamma(c1 - a + 1) - math.lgamma(r2 - (c1 - a) + 1)
        - (math.lgamma(n + 1) - math.lgamma(c1 + 1) - math.lgamma(n - c1 + 1))
    )


def fisher_exact_2x2(a: int, b: int, c: int, d: int, use_scipy: bool) -> float:
    if use_scipy and HAS_SCIPY:
        _, p = sp_stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
        return float(p)
    r1, r2, c1, n = a + b, c + d, a + c, a + b + c + d
    p_obs = _hypergeom_pmf(a, r1, r2, c1, n)
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    p_sum = 0.0
    for x in range(lo, hi + 1):
        px = _hypergeom_pmf(x, r1, r2, c1, n)
        if px <= p_obs * (1.0 + 1e-12):
            p_sum += px
    return min(1.0, p_sum)


def analyze_contingency(
    rows: List[Dict[str, Any]],
    cfg: Dict[str, Any],
    seed: int,
    n_boot: int,
    use_scipy: bool,
    exceptions: List[Dict[str, Any]],
) -> Dict[str, Any]:
    row_col, col_col = cfg["row_col"], cfg["col_col"]
    pairs = []
    dropped = 0
    for r in rows:
        a, b = r.get(row_col), r.get(col_col)
        if a is None or b is None or str(a).strip() == "" or str(b).strip() == "":
            dropped += 1
        else:
            pairs.append((str(a).strip(), str(b).strip()))

    n = len(pairs)
    row_lvls = sorted({a for a, _ in pairs})
    col_lvls = sorted({b for _, b in pairs})
    if len(row_lvls) < 2 or len(col_lvls) < 2 or n == 0:
        exceptions.append({"exception_type": "degenerate_contingency_table", "analysis_id": cfg.get("id"), "detail": "Need >=2 levels in both categorical variables."})
        return {"id": cfg.get("id"), "type": "contingency_table", "status": "degenerate_table"}

    counts = Counter(pairs)
    obs = [[counts[(rl, cl)] for cl in col_lvls] for rl in row_lvls]
    r_sums = [sum(row) for row in obs]
    c_sums = [sum(obs[i][j] for i in range(len(row_lvls))) for j in range(len(col_lvls))]
    exp = [[r_sums[i] * c_sums[j] / n for j in range(len(col_lvls))] for i in range(len(row_lvls))]
    min_exp = min(e for row in exp for e in row)
    chi2_stat = sum(((obs[i][j] - exp[i][j]) ** 2) / exp[i][j] for i in range(len(row_lvls)) for j in range(len(col_lvls)) if exp[i][j] > 0)
    df = (len(row_lvls) - 1) * (len(col_lvls) - 1)
    p_chi2 = chi2_sf(chi2_stat, df, use_scipy=use_scipy)

    # Bias-corrected Cramer's V (Bergsma 2013)
    phi2 = chi2_stat / n
    r_cnt, c_cnt = len(row_lvls), len(col_lvls)
    phi2_corr = max(0.0, phi2 - ((c_cnt - 1) * (r_cnt - 1)) / (n - 1)) if n > 1 else 0.0
    r_corr = r_cnt - ((r_cnt - 1) ** 2) / (n - 1) if n > 1 else r_cnt
    c_corr = c_cnt - ((c_cnt - 1) ** 2) / (n - 1) if n > 1 else c_cnt
    denom_v = min(r_corr - 1.0, c_corr - 1.0)
    cramers_v = math.sqrt(phi2_corr / denom_v) if denom_v > 0 else 0.0

    # Bootstrap CI on Cramer's V
    rng = random.Random(seed)
    v_boots = []
    for _ in range(min(n_boot, 500)):
        bp = [pairs[rng.randrange(n)] for _ in range(n)]
        bc = Counter(bp)
        b_obs = [[bc[(rl, cl)] for cl in col_lvls] for rl in row_lvls]
        br = [sum(row) for row in b_obs]
        bcol = [sum(b_obs[i][j] for i in range(r_cnt)) for j in range(c_cnt)]
        bchi = sum(((b_obs[i][j] - br[i] * bcol[j] / n) ** 2) / (br[i] * bcol[j] / n) for i in range(r_cnt) for j in range(c_cnt) if br[i] * bcol[j] > 0)
        bphi2 = max(0.0, bchi / n - ((c_cnt - 1) * (r_cnt - 1)) / max(1, n - 1))
        v_boots.append(math.sqrt(bphi2 / denom_v) if denom_v > 0 else 0.0)
    v_ci = [r6(percentile_linear(sorted(v_boots), 0.025)), r6(percentile_linear(sorted(v_boots), 0.975))] if len(v_boots) >= 50 else None

    fisher_p = None
    or_info = None
    if r_cnt == 2 and c_cnt == 2:
        a, b, c, d = obs[0][0], obs[0][1], obs[1][0], obs[1][1]
        fisher_p = fisher_exact_2x2(a, b, c, d, use_scipy=use_scipy)
        corr = 0.5 if 0 in (a, b, c, d) else 0.0
        a2, b2, c2, d2 = a + corr, b + corr, c + corr, d + corr
        or_val = (a2 * d2) / (b2 * c2)
        se_log_or = math.sqrt(1.0 / a2 + 1.0 / b2 + 1.0 / c2 + 1.0 / d2)
        or_ci = [r6(math.exp(math.log(or_val) - 1.959964 * se_log_or)), r6(math.exp(math.log(or_val) + 1.959964 * se_log_or))]
        p1 = a / (a + b) if (a + b) > 0 else 0.0
        p2 = c / (c + d) if (c + d) > 0 else 0.0
        rd = p1 - p2
        se_rd = math.sqrt(p1 * (1 - p1) / max(1, a + b) + p2 * (1 - p2) / max(1, c + d))
        or_info = {
            "odds_ratio": r6(or_val),
            "ci95_odds_ratio": or_ci,
            "haldane_anscombe_0_5_applied": corr > 0,
            "risk_difference": r6(rd),
            "ci95_risk_difference": [r6(rd - 1.959964 * se_rd), r6(rd + 1.959964 * se_rd)],
        }

    use_fisher = (r_cnt == 2 and c_cnt == 2 and min_exp < 5.0)
    if min_exp < 5.0 and not (r_cnt == 2 and c_cnt == 2):
        exceptions.append({"exception_type": "small_expected_cell_count", "analysis_id": cfg.get("id"), "min_expected": r6(min_exp)})

    primary_m = "fisher_exact_2x2" if use_fisher else "pearson_chi_square"
    primary_p = fisher_p if use_fisher else p_chi2
    return {
        "id": cfg.get("id", f"contingency_{row_col}_x_{col_col}"),
        "type": "contingency_table",
        "status": "completed",
        "row_col": row_col,
        "col_col": col_col,
        "row_levels": row_lvls,
        "col_levels": col_lvls,
        "n_complete": n,
        "n_dropped_missing": dropped,
        "observed_table": obs,
        "assumptions": {
            "min_expected_cell_count": r6(min_exp),
            "chi2_approximation_valid": min_exp >= 5.0,
            "routing_reason": "Min expected count < 5 in 2x2 table; routed to Fisher's exact test." if use_fisher else "Pearson chi-square test.",
        },
        "primary_method": primary_m,
        "primary_test": {"test": primary_m, "statistic": None if use_fisher else r6(chi2_stat), "df": None if use_fisher else df, "p_value": r6(primary_p)},
        "chi_square": {"statistic": r6(chi2_stat), "df": df, "p_value": r6(p_chi2)},
        "fisher_exact_p": r6(fisher_p),
        "effect_sizes": {
            "cramers_v_bias_corrected": {"value": r6(cramers_v), "ci95": v_ci, "formula": "Bergsma (2013) bias-corrected Cramer's V"},
            **(or_info or {}),
        },
        "recommended_charts": ["100% stacked or grouped proportion bar chart annotated with exact cell counts (n) and 95% CIs"],
        "interpretation": (
            f"Association between {row_col} and {col_col} (n={n}): primary test {primary_m} p={r6(primary_p)}, "
            f"bias-corrected Cramer's V={r6(cramers_v)} (95% bootstrap CI: {v_ci})."
        ),
    }


# ---------------------------------------------------------------------------
# Source Loader (CSV / TSV / JSON / JSONL / Read-Only SQLite)
# ---------------------------------------------------------------------------

def load_source_rows(source_cfg: Dict[str, Any], missing_tokens: set[str], exceptions: List[Dict[str, Any]]) -> Tuple[List[str], List[Dict[str, Any]], Dict[str, Any]]:
    stype = source_cfg.get("type", "csv").lower()
    meta: Dict[str, Any] = {"source_type": stype}

    if stype == "sqlite":
        db_path = Path(source_cfg["db_path"])
        meta["db_path"] = str(db_path)
        if not db_path.exists():
            raise FileNotFoundError(f"SQLite database not found: {db_path}")
        meta["sha256"] = sha256_file(db_path)
        query = source_cfg.get("query")
        if not query:
            tbl = source_cfg["table"].replace('"', '""')
            query = f'SELECT * FROM "{tbl}"'
        meta["sql_query"] = query
        uri = f"file:{db_path.resolve().as_posix()}?mode=ro"
        conn = sqlite3.connect(uri, uri=True, timeout=10.0)
        try:
            cur = conn.cursor()
            cur.execute(query)
            headers = [d[0] for d in cur.description or []]
            raw_rows = [{headers[i]: row[i] for i in range(len(headers))} for row in cur.fetchall()]
        finally:
            conn.close()
    else:
        fpath = Path(source_cfg["path"])
        meta["path"] = str(fpath)
        if not fpath.exists():
            raise FileNotFoundError(f"Data file not found: {fpath}")
        meta["sha256"] = sha256_file(fpath)
        raw_bytes = fpath.read_bytes()
        text = ""
        for enc in ("utf-8-sig", "utf-8", "gb18030", "cp1252", "latin-1"):
            try:
                text = raw_bytes.decode(enc)
                meta["encoding"] = enc
                break
            except UnicodeDecodeError:
                continue
        if stype in ("json", "jsonl"):
            if stype == "json":
                obj = json.loads(text)
                raw_rows = obj if isinstance(obj, list) else obj.get(source_cfg.get("records_key", "data"), [])
            else:
                raw_rows = [json.loads(ln) for ln in text.splitlines() if ln.strip()]
            headers = list(dict.fromkeys(k for r in raw_rows if isinstance(r, dict) for k in r.keys()))
        else:
            delim = source_cfg.get("delimiter") or ("\t" if stype == "tsv" or fpath.suffix.lower() in (".tsv", ".tab") else ",")
            reader = csv.DictReader(io.StringIO(text.replace("\x00", "")), delimiter=delim)
            headers = list(reader.fieldnames or [])
            raw_rows = [dict(r) for r in reader if any((v or "").strip() for v in r.values())]

    # Typed parsing (never coerce missing to 0!)
    numeric_cols = set(source_cfg.get("numeric_columns") or [])
    parsed_rows: List[Dict[str, Any]] = []
    coercion_errors: Counter[str] = Counter()
    for row in raw_rows:
        out_r: Dict[str, Any] = {}
        for h in headers:
            v = row.get(h)
            if v is None:
                out_r[h] = None
                continue
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                out_r[h] = float(v) if math.isfinite(v) else None
                continue
            s = str(v).strip()
            if s.lower() in missing_tokens:
                out_r[h] = None
                continue
            if h in numeric_cols:
                try:
                    fv = float(s.replace(",", "").replace("−", "-"))
                    out_r[h] = fv if math.isfinite(fv) else None
                except ValueError:
                    out_r[h] = None
                    coercion_errors[h] += 1
            else:
                # Auto-parse numeric if not explicitly string
                if h not in set(source_cfg.get("categorical_columns") or []):
                    try:
                        fv = float(s.replace(",", "").replace("−", "-"))
                        out_r[h] = fv if math.isfinite(fv) else s
                    except ValueError:
                        out_r[h] = s
                else:
                    out_r[h] = s
        parsed_rows.append(out_r)

    for col, cnt in coercion_errors.items():
        exceptions.append({
            "exception_type": "non_numeric_tokens_in_numeric_column",
            "column": col,
            "count": cnt,
            "detail": f"{cnt} non-numeric token(s) in '{col}' set to None (NOT coerced to 0).",
        })

    return headers, parsed_rows, meta


# ---------------------------------------------------------------------------
# Main Runner
# ---------------------------------------------------------------------------

def run_analysis(spec_path: Path, out_dir: Path, work_dir: Path, force_stdlib: bool = False) -> Dict[str, Any]:
    spec = json.loads(spec_path.read_text(encoding="utf-8-sig"))
    out_dir.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)

    use_scipy = (not force_stdlib) and HAS_SCIPY
    seed = int(spec.get("seed", 42))
    n_boot = int(spec.get("bootstrap_resamples", 1000))
    units: Dict[str, str] = spec.get("units") or {}
    prep = spec.get("preprocessing") or {}
    missing_tokens = set(DEFAULT_MISSING_TOKENS) | {t.strip().lower() for t in (prep.get("missing_tokens") or [])}
    exceptions: List[Dict[str, Any]] = []

    try:
        headers, raw_rows, source_meta = load_source_rows(spec["source"], missing_tokens, exceptions)
    except Exception as exc:
        exceptions.append({"exception_type": "source_load_or_sqlite_error", "severity": "error", "detail": str(exc)})
        err_report = {
            "engine_version": ENGINE_VERSION,
            "status": "blocked_source_error",
            "error": str(exc),
            "exceptions": exceptions,
        }
        (out_dir / "exceptions.json").write_text(json.dumps(exceptions, ensure_ascii=False, indent=2), encoding="utf-8")
        (out_dir / "statistical_results.json").write_text(json.dumps(err_report, ensure_ascii=False, indent=2), encoding="utf-8")
        return err_report

    # Exact duplicate accounting
    n_raw = len(raw_rows)
    seen_sigs: set[Tuple[Any, ...]] = set()
    dedup_rows: List[Dict[str, Any]] = []
    for r in raw_rows:
        sig = tuple(r.get(h) for h in headers)
        if sig not in seen_sigs:
            seen_sigs.add(sig)
            dedup_rows.append(r)
    n_exact_dups = n_raw - len(dedup_rows)
    dup_policy = prep.get("duplicate_policy", "keep_with_sensitivity")
    analyzed_rows = dedup_rows if dup_policy == "deduplicate_exact" else raw_rows

    if n_exact_dups > 0:
        exceptions.append({
            "exception_type": "exact_duplicate_rows_detected",
            "severity": "info",
            "count": n_exact_dups,
            "duplicate_policy": dup_policy,
            "detail": (
                f"Detected {n_exact_dups} exact duplicate row(s). Policy='{dup_policy}': "
                + ("deduplicated prior to primary analysis." if dup_policy == "deduplicate_exact" else "retained in primary analysis (may represent distinct replicates); check duplicate sensitivity.")
            ),
        })

    # Flag unspecified units on numeric columns
    for col in (spec["source"].get("numeric_columns") or []):
        if col not in units:
            exceptions.append({
                "exception_type": "unit_unspecified",
                "severity": "warning",
                "column": col,
                "detail": f"No explicit physical unit declared for numeric column '{col}'; confirm unit before publishing.",
            })

    # Save exact analyzed dataset CSV to work_dir for independent verification recomputation
    analyzed_csv = work_dir / "analyzed_dataset.csv"
    with analyzed_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=headers)
        writer.writeheader()
        for r in analyzed_rows:
            writer.writerow({h: "" if r.get(h) is None else r.get(h) for h in headers})

    # Global descriptive statistics on all numeric columns
    num_cols_all = [
        h for h in headers
        if any(isinstance(r.get(h), (int, float)) for r in analyzed_rows)
        and h not in set(spec["source"].get("categorical_columns") or [])
    ]
    overall_descriptive = {}
    for col in num_cols_all:
        vals = [float(r[col]) for r in analyzed_rows if isinstance(r.get(col), (int, float)) and math.isfinite(r[col])]
        d_col = compute_descriptive(vals, len(analyzed_rows), units.get(col), use_scipy)
        overall_descriptive[col] = d_col
        if d_col.get("missing_rate", 0.0) > 0.20:
            exceptions.append({
                "exception_type": "high_missingness_warning",
                "severity": "warning",
                "column": col,
                "missing_rate": d_col["missing_rate"],
                "detail": f"Column '{col}' has {d_col['missing_rate']*100:.1f}% missing values (>20%); inspect missingness mechanism.",
            })

    # Execute requested analyses
    analyses_out: List[Dict[str, Any]] = []
    for idx, a_cfg in enumerate(spec.get("analyses") or []):
        atype = a_cfg["type"]
        a_seed = seed + (idx + 1) * 101
        if atype == "descriptive":
            cols = a_cfg.get("columns") or num_cols_all
            gcol = a_cfg.get("group_col")
            if gcol:
                grouped: Dict[str, Dict[str, Any]] = {}
                g_lvls = sorted({str(r[gcol]).strip() for r in analyzed_rows if r.get(gcol) is not None and str(r[gcol]).strip() != ""})
                for gl in g_lvls:
                    sub = [r for r in analyzed_rows if r.get(gcol) is not None and str(r[gcol]).strip() == gl]
                    grouped[gl] = {
                        c: compute_descriptive([float(r[c]) for r in sub if isinstance(r.get(c), (int, float))], len(sub), units.get(c), use_scipy)
                        for c in cols
                    }
                analyses_out.append({"id": a_cfg.get("id", "descriptive_grouped"), "type": "descriptive", "status": "completed", "group_col": gcol, "by_group": grouped})
            else:
                analyses_out.append({"id": a_cfg.get("id", "descriptive_overall"), "type": "descriptive", "status": "completed", "overall": {c: overall_descriptive.get(c) for c in cols}})
        elif atype == "two_group_independent":
            res = analyze_two_group_independent(analyzed_rows, a_cfg, units, a_seed, n_boot, use_scipy, exceptions)
            if n_exact_dups > 0 and dup_policy == "keep_with_sensitivity" and res.get("status") == "completed":
                dup_exc: List[Dict[str, Any]] = []
                res_dedup = analyze_two_group_independent(dedup_rows, a_cfg, units, a_seed, 300, use_scipy, dup_exc)
                res["sensitivity"]["exact_duplicates"] = {
                    "duplicates_removed": n_exact_dups,
                    "dedup_primary_p": (res_dedup.get("primary_test") or {}).get("p_value"),
                    "conclusion_stable_at_0_05": (
                        res["primary_test"].get("p_value") is not None
                        and (res_dedup.get("primary_test") or {}).get("p_value") is not None
                        and ((res["primary_test"]["p_value"] < 0.05) == (res_dedup["primary_test"]["p_value"] < 0.05))
                    ),
                }
            analyses_out.append(res)
        elif atype == "two_group_paired":
            analyses_out.append(analyze_two_group_paired(analyzed_rows, a_cfg, units, a_seed, n_boot, use_scipy, exceptions))
        elif atype == "multi_group_independent":
            res = analyze_multi_group_independent(analyzed_rows, a_cfg, units, a_seed, n_boot, use_scipy, exceptions)
            if n_exact_dups > 0 and dup_policy == "keep_with_sensitivity" and res.get("status") == "completed":
                dup_exc2: List[Dict[str, Any]] = []
                res_dedup = analyze_multi_group_independent(dedup_rows, a_cfg, units, a_seed, 300, use_scipy, dup_exc2)
                res["sensitivity"]["exact_duplicates"] = {
                    "duplicates_removed": n_exact_dups,
                    "dedup_primary_p": (res_dedup.get("primary_test") or {}).get("p_value"),
                    "conclusion_stable_at_0_05": (
                        res["primary_test"].get("p_value") is not None
                        and (res_dedup.get("primary_test") or {}).get("p_value") is not None
                        and ((res["primary_test"]["p_value"] < 0.05) == (res_dedup["primary_test"]["p_value"] < 0.05))
                    ),
                }
            analyses_out.append(res)
        elif atype == "correlation":
            analyses_out.append(analyze_correlations(analyzed_rows, a_cfg, units, a_seed, n_boot, use_scipy, exceptions))
        elif atype == "ols_regression":
            analyses_out.append(analyze_ols_regression(analyzed_rows, a_cfg, units, use_scipy, exceptions))
        elif atype == "contingency_table":
            analyses_out.append(analyze_contingency(analyzed_rows, a_cfg, a_seed, n_boot, use_scipy, exceptions))
        else:
            exceptions.append({"exception_type": "unknown_analysis_type", "analysis_id": a_cfg.get("id"), "type": atype})

    accounting = {
        "n_raw_rows": n_raw,
        "n_exact_duplicate_extra_rows": n_exact_dups,
        "duplicate_policy": dup_policy,
        "n_analyzed_rows": len(analyzed_rows),
        "balance_residual": (n_raw - n_exact_dups - len(analyzed_rows)) if dup_policy == "deduplicate_exact" else (n_raw - len(analyzed_rows)),
    }

    results_payload = {
        "engine_version": ENGINE_VERSION,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "math_backend": "scipy+numpy" if use_scipy else "python_stdlib",
        "seed": seed,
        "bootstrap_resamples": n_boot,
        "source": source_meta,
        "sample_accounting": accounting,
        "units": units,
        "overall_descriptive": overall_descriptive,
        "analyses": analyses_out,
        "exceptions_count": len(exceptions),
        "exceptions": exceptions,
    }

    res_json_path = out_dir / "statistical_results.json"
    res_json_path.write_text(json.dumps(results_payload, ensure_ascii=False, indent=2), encoding="utf-8")
    (out_dir / "exceptions.json").write_text(json.dumps(exceptions, ensure_ascii=False, indent=2), encoding="utf-8")

    # Programmatically render statistical_report.md directly from results_payload
    md = [
        "# Statistical Analysis & Result Interpretation Report",
        "",
        f"- **Generated (UTC)**: `{results_payload['generated_at_utc']}`",
        f"- **Engine / Backend**: `{ENGINE_VERSION}` (`{results_payload['math_backend']}`, seed=`{seed}`)",
        f"- **Source**: `{source_meta.get('db_path') or source_meta.get('path')}` (`{source_meta['source_type']}`, SHA-256: `{source_meta.get('sha256', '')[:16]}...`)",
        f"- **Sample Accounting**: `n_raw={accounting['n_raw_rows']}`, `n_exact_duplicates={accounting['n_exact_duplicate_extra_rows']}` (policy: `{dup_policy}`), `n_analyzed={accounting['n_analyzed_rows']}` (residual: `{accounting['balance_residual']}`)",
        "",
        "## 1. Overall Descriptive Statistics",
        "",
        "| Variable | Unit | n_valid | n_missing | Mean | SD | 95% CI (Mean) | Median | IQR | IQR Outliers |",
        "|---|---|---:|---:|---:|---:|---|---:|---:|---:|",
    ]
    for col, d in overall_descriptive.items():
        if d.get("all_null"):
            md.append(f"| `{col}` | `{d.get('unit') or '-'}` | 0 | {d['n_missing']} | - | - | - | - | - | - |")
        else:
            md.append(
                f"| `{col}` | `{d.get('unit') or '-'}` | {d['n_valid']} | {d['n_missing']} | "
                f"{d['mean']} | {d['sd']} | `{d['ci95_mean']}` | {d['median']} | {d['iqr']} | {d['iqr_outlier_count']} |"
            )

    md.extend(["", "## 2. Inferential Analyses, Effect Sizes, CIs & Interpretations", ""])
    for a in analyses_out:
        md.append(f"### `{a.get('id')}` (`{a.get('type')}` — status: `{a.get('status')}`)")
        md.append("")
        if a.get("primary_method"):
            md.append(f"- **Primary Method**: `{a['primary_method']}`")
        if a.get("primary_test"):
            md.append(f"- **Primary Test Result**: `{json.dumps(a['primary_test'], ensure_ascii=False)}`")
        if a.get("effect_sizes"):
            md.append(f"- **Effect Sizes & 95% CIs**: `{json.dumps(a['effect_sizes'], ensure_ascii=False)}`")
        if a.get("model_fit"):
            md.append(f"- **Model Fit**: `{json.dumps(a['model_fit'], ensure_ascii=False)}`")
        if a.get("by_group"):
            md.append("| Group | Variable | Unit | n_valid | n_missing | Mean | SD | 95% CI (Mean) | Median | IQR |")
            md.append("|---|---|---|---:|---:|---:|---:|---|---:|---:|")
            for grp_nm, cols_d in a["by_group"].items():
                for c_nm, d_c in cols_d.items():
                    md.append(
                        f"| `{grp_nm}` | `{c_nm}` | `{d_c.get('unit') or '-'}` | {d_c.get('n_valid', 0)} | {d_c.get('n_missing', 0)} | "
                        f"{d_c.get('mean')} | {d_c.get('sd')} | `{d_c.get('ci95_mean')}` | {d_c.get('median')} | {d_c.get('iqr')} |"
                    )
            md.append("")
        if a.get("type") == "correlation" and a.get("results"):
            md.append("| Predictor | n | Primary | Pearson r (95% CI) | Spearman ρ (95% CI) | p_raw | p_holm | p_bh_fdr |")
            md.append("|---|---:|---|---|---|---:|---:|---:|")
            for it in a["results"]:
                md.append(
                    f"| `{it['predictor']}` | {it.get('n')} | `{it.get('primary_method')}` | "
                    f"{it.get('pearson_r')} `{it.get('pearson_ci95')}` | {it.get('spearman_rho')} `{it.get('spearman_ci95')}` | "
                    f"{it.get('p_raw')} | {it.get('p_holm', '-')} | {it.get('p_bh_fdr', '-')} |"
                )
            md.append("")
        if a.get("coefficients"):
            md.append("| Term | Estimate | Std Beta | SE (Classic) | SE (HC3) | 95% CI (HC3) | p (Classic) | p (HC3) | VIF |")
            md.append("|---|---:|---:|---:|---:|---|---:|---:|---:|")
            for cf in a["coefficients"]:
                md.append(
                    f"| `{cf['term']}` | {cf['estimate']} | {cf.get('standardized_beta')} | {cf['se_classical']} | "
                    f"{cf['se_hc3']} | `{cf['ci95_hc3']}` | {cf['p_classical']} | {cf['p_hc3']} | {cf.get('vif', '-')} |"
                )
            md.append("")
        if a.get("pairwise_posthoc"):
            md.append("")
            md.append("| Pair | Method | Mean Diff | 95% CI | Hedges' g | Cliff's δ | p_raw | p_holm | p_bh_fdr |")
            md.append("|---|---|---:|---|---:|---:|---:|---:|---:|")
            for pr in a["pairwise_posthoc"]["pairs"]:
                md.append(
                    f"| {pr['pair']} | `{pr['method']}` | {pr['mean_diff']} | `{pr['ci95_mean_diff']}` | "
                    f"{pr['hedges_g']} | {pr['cliffs_delta']} | {pr['p_raw']} | {pr['p_holm']} | {pr['p_bh_fdr']} |"
                )
        if a.get("interpretation"):
            md.extend(["", f"**Interpretation**: {a['interpretation']}"])
        if a.get("recommended_charts"):
            md.extend(["", "**Recommended Charts**: " + "; ".join(a["recommended_charts"])])
        md.append("")

    md.extend([
        "## 3. Sensitivity, Limitations & Exceptions",
        "",
        "- **Confidence Interval Interpretation Guardrail**: All 95% CIs quantify uncertainty of population parameter estimates under repeated sampling, NOT the range of individual observations.",
        "- **Statistical vs. Practical Significance**: Statistical significance (p < 0.05) depends on sample size and does not establish practical importance or causal effect on its own.",
        f"- **Exceptions Logged**: {len(exceptions)} (`exceptions.json`)",
        "",
    ])
    for ex in exceptions[:20]:
        md.append(f"- `{ex.get('exception_type')}`: {ex.get('detail', json.dumps(ex, ensure_ascii=False))}")

    (out_dir / "statistical_report.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    # Manifest with package versions & checksums
    pkg_versions = {"python": sys.version.split()[0], "sqlite3": sqlite3.sqlite_version}
    if HAS_NUMPY:
        pkg_versions["numpy"] = getattr(np, "__version__", "unknown")
    if HAS_SCIPY:
        import scipy  # type: ignore
        pkg_versions["scipy"] = getattr(scipy, "__version__", "unknown")

    manifest = {
        "engine_version": ENGINE_VERSION,
        "executed_at_utc": datetime.now(timezone.utc).isoformat(),
        "environment_versions": pkg_versions,
        "math_backend": results_payload["math_backend"],
        "seed": seed,
        "spec_file": str(spec_path),
        "spec_sha256": sha256_file(spec_path),
        "source": source_meta,
        "sample_accounting": accounting,
        "outputs": {
            "statistical_results_json": str(res_json_path),
            "statistical_results_sha256": sha256_file(res_json_path),
            "statistical_report_md": str(out_dir / "statistical_report.md"),
            "exceptions_json": str(out_dir / "exceptions.json"),
            "analyzed_dataset_csv": str(analyzed_csv),
        },
    }
    (out_dir / "run_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproducible scientific statistical analysis engine.")
    parser.add_argument("--spec", type=Path, required=True, help="Path to analysis_spec.json.")
    parser.add_argument("--out-dir", type=Path, default=Path("/app/output"), help="Output directory.")
    parser.add_argument("--work-dir", type=Path, default=Path("/app/work"), help="Work directory.")
    parser.add_argument("--force-stdlib", action="store_true", help="Force pure-Python stdlib math backend (for cross-backend verification).")
    args = parser.parse_args()

    manifest = run_analysis(args.spec, args.out_dir, args.work_dir, force_stdlib=args.force_stdlib)
    print(json.dumps({
        "status": manifest.get("status", "completed"),
        "math_backend": manifest.get("math_backend"),
        "sample_accounting": manifest.get("sample_accounting"),
        "statistical_results_json": (manifest.get("outputs") or {}).get("statistical_results_json"),
    }, ensure_ascii=False, indent=2))
    return 0 if manifest.get("status") != "blocked_source_error" else 1


if __name__ == "__main__":
    sys.exit(main())
