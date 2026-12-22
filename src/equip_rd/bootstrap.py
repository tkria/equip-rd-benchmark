"""Shared bootstrap for iteration 4 (configs/poc.yaml -> iteration4.bootstrap).

Hit matrices are backgrounds x diseases (1 = hit, 0 = miss, NaN = cell not defined, e.g. a disease a
predictor does not score). A crossed replicate resamples backgrounds and diseases with replacement;
its mean is computed from resampling counts, w_bg @ h @ w_dis / (sum of weights over defined cells),
so a replicate costs two matrix products instead of an indexing copy.

Paired contrast: two groups ranked on the same diseases share ONE disease draw per replicate, and each
side resamples its own backgrounds. The iteration-3 scripts drew diseases independently per side;
`crossed_diff(..., paired=False)` keeps that behaviour for the regression check.

Every table draws from its own generator, `stream(table_id, seed)`, so adding or reordering tables
never moves another table's intervals.
"""

from __future__ import annotations

import hashlib

import numpy as np
from scipy.stats import norm


def stream(table_id: str, seed: int) -> np.random.Generator:
    """Independent generator for one table: seed = sha256(table_id + seed)."""
    digest = hashlib.sha256(f"{table_id}{seed}".encode()).digest()
    return np.random.default_rng(int.from_bytes(digest[:8], "big"))


def _counts(rng: np.random.Generator, n: int, reps: int) -> np.ndarray:
    """reps x n matrix of resampling counts (multinomial draw of n out of n)."""
    return rng.multinomial(n, np.full(n, 1.0 / n), size=reps).astype(float)


def _weighted_means(h: np.ndarray, wb: np.ndarray, wd: np.ndarray) -> np.ndarray:
    defined = ~np.isnan(h)
    num = ((wb @ np.where(defined, h, 0.0)) * wd).sum(axis=1)
    den = ((wb @ defined.astype(float)) * wd).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den


def _interval(est: float, boots: np.ndarray) -> tuple[float, float, float]:
    b = boots[~np.isnan(boots)]
    return float(est), float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))


def crossed_mean(h: np.ndarray, reps: int, rng: np.random.Generator, return_boots: bool = False):
    """Mean of a backgrounds x diseases matrix with a crossed bootstrap interval."""
    wb, wd = _counts(rng, h.shape[0], reps), _counts(rng, h.shape[1], reps)
    boots = _weighted_means(h, wb, wd)
    out = _interval(float(np.nanmean(h)), boots)
    return (*out, boots) if return_boots else out


def crossed_diff(h1: np.ndarray, h0: np.ndarray, reps: int, rng: np.random.Generator,
                 paired: bool = True, return_boots: bool = False):
    """Mean(h1) - mean(h0). Columns (diseases) must be aligned when paired."""
    if paired and h1.shape[1] != h0.shape[1]:
        raise ValueError("paired contrast needs the same diseases (columns) on both sides")
    wb1, wb0 = _counts(rng, h1.shape[0], reps), _counts(rng, h0.shape[0], reps)
    wd1 = _counts(rng, h1.shape[1], reps)
    wd0 = wd1 if paired else _counts(rng, h0.shape[1], reps)
    boots = _weighted_means(h1, wb1, wd1) - _weighted_means(h0, wb0, wd0)
    out = _interval(float(np.nanmean(h1) - np.nanmean(h0)), boots)
    return (*out, boots) if return_boots else out


def did(h1a: np.ndarray, h1b: np.ndarray, h0a: np.ndarray, h0b: np.ndarray, reps: int,
        rng: np.random.Generator, return_boots: bool = False):
    """Difference in differences (h1a - h1b) - (h0a - h0b), paired throughout.

    a/b are two conditions on the same backgrounds and diseases (e.g. two predictors); 1/0 are the
    group and its reference. One disease draw is shared by all four matrices and one background draw
    by each side's two conditions.
    """
    wb1, wb0 = _counts(rng, h1a.shape[0], reps), _counts(rng, h0a.shape[0], reps)
    wd = _counts(rng, h1a.shape[1], reps)
    boots = ((_weighted_means(h1a, wb1, wd) - _weighted_means(h1b, wb1, wd))
             - (_weighted_means(h0a, wb0, wd) - _weighted_means(h0b, wb0, wd)))
    est = (np.nanmean(h1a) - np.nanmean(h1b)) - (np.nanmean(h0a) - np.nanmean(h0b))
    out = _interval(float(est), boots)
    return (*out, boots) if return_boots else out


def paired_ratio(a: np.ndarray, b: np.ndarray, reps: int, rng: np.random.Generator, stat=np.median):
    """stat(a) / stat(b) where a[i] and b[i] belong to the same background (e.g. N vs full size)."""
    idx = rng.integers(0, len(a), (reps, len(a)))
    boots = stat(a[idx], axis=1) / stat(b[idx], axis=1)
    return _interval(float(stat(a) / stat(b)), boots)


def ratio(a: np.ndarray, b: np.ndarray, reps: int, rng: np.random.Generator, stat=np.median):
    """stat(a) / stat(b) for two independent sets of backgrounds (e.g. a population vs CEU)."""
    ia = rng.integers(0, len(a), (reps, len(a)))
    ib = rng.integers(0, len(b), (reps, len(b)))
    boots = stat(a[ia], axis=1) / stat(b[ib], axis=1)
    return _interval(float(stat(a) / stat(b)), boots)


def mean(v: np.ndarray, reps: int, rng: np.random.Generator):
    """Mean over backgrounds with a percentile interval."""
    boots = v[rng.integers(0, len(v), (reps, len(v)))].mean(axis=1)
    return _interval(float(v.mean()), boots)


def mdd(boots: np.ndarray, alpha: float = 0.05, power: float = 0.80) -> float:
    """Minimum detectable difference: (z_{1-alpha/2} + z_power) x bootstrap SE."""
    return float((norm.ppf(1 - alpha / 2) + norm.ppf(power)) * np.nanstd(boots, ddof=1))
