"""Finding 2: Clan-level diversity of Menzerath's law across nine sperm whale clans.

Compares each clan's log(mean_ICI) vs log(nClicks) slope b = -slope against:
1. Constant-gap null: b = 0 (interval length unrelated to click count).
2. Shuffled-duration null: b_dur (total coda durations shuffled across click counts,
   which gives b around 1.1 to 1.25 when total duration is fixed).

Always counts EC2 as Caribbean. Reports REG separately by region (GAL, CHL_N, PNG, TON)
and flags low within_clan_correlation days.
"""
from __future__ import annotations

import collections
import math
from typing import Any

import numpy as np

from .loaders import PACIFIC_CLANS, S02_CUTOFFS


def _suff(rs: list[dict[str, Any]]) -> np.ndarray:
    x = np.log(np.array([r["nc"] for r in rs], dtype=float))
    y = np.log(np.array([r["dur"] / (r["nc"] - 1) for r in rs], dtype=float))
    return np.array([len(x), float(x.sum()), float(y.sum()), float(x @ x), float(x @ y)], dtype=float)


def _b_from_suff(s: np.ndarray) -> float:
    n, sx, sy, sxx, sxy = s
    denom = sxx - sx * sx / n
    if abs(denom) < 1e-12:
        return 0.0
    return float(-(sxy - sx * sy / n) / denom)


def _clan_menzerath(
    rs: list[dict[str, Any]],
    rng: np.random.Generator,
    n_boot: int = 4000,
    n_shuf: int = 500,
) -> dict[str, Any]:
    by_dt: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for r in rs:
        by_dt[r["date"]].append(r)
    dates = sorted(by_dt)
    g = np.array([_suff(by_dt[d]) for d in dates], dtype=float)
    b_obs = _b_from_suff(g.sum(axis=0))

    # Within-date demeaned slope
    xw, yw = [], []
    for d in dates:
        v = by_dt[d]
        if len(v) < 2:
            continue
        x = np.log(np.array([r["nc"] for r in v], dtype=float))
        y = np.log(np.array([r["dur"] / (r["nc"] - 1) for r in v], dtype=float))
        xw.append(x - x.mean())
        yw.append(y - y.mean())
    if xw:
        xa, ya = np.concatenate(xw), np.concatenate(yw)
        b_within = float(-(xa @ ya) / max(float(xa @ xa), 1e-12))
    else:
        b_within = None

    k = len(g)
    if k >= 2:
        idx = rng.integers(0, k, size=(n_boot, k))
        sums = g[idx].sum(axis=1)
        bs = np.array([_b_from_suff(s) for s in sums], dtype=float)
        lo, hi = [float(v) for v in np.percentile(bs, [2.5, 97.5])]
        p_ge0 = float((1 + np.sum(bs >= 0.0)) / (n_boot + 1))
    else:
        lo, hi, p_ge0 = b_obs, b_obs, float("nan")

    # Shuffled-duration trivial null: total duration independent of nClicks
    n_arr = np.array([r["nc"] for r in rs], dtype=float)
    d_arr = np.array([r["dur"] for r in rs], dtype=float)
    ln_arr = np.log(n_arr)
    null_b = np.empty(n_shuf, dtype=float)
    for s in range(n_shuf):
        dp = rng.permutation(d_arr)
        y = np.log(dp / (n_arr - 1.0))
        null_b[s] = float(-np.polyfit(ln_arr, y, 1)[0])
    null_mean = float(null_b.mean())
    null_lo, null_hi = [float(v) for v in np.percentile(null_b, [2.5, 97.5])]

    if lo > 0.0 and hi < null_lo:
        category = "non_trivial_compression"
    elif lo <= 0.0 <= hi:
        category = "near_constant_gap_null"
    elif lo <= null_mean <= hi or hi >= null_lo:
        category = "near_constant_duration_null"
    else:
        category = "other"

    return {
        "n_codas": int(len(rs)),
        "n_dates": int(k),
        "b_obs": round(b_obs, 4),
        "ci95": [round(lo, 4), round(hi, 4)],
        "b_within_date": round(b_within, 4) if b_within is not None else None,
        "p_b_ge_0": round(p_ge0, 5) if math.isfinite(p_ge0) else None,
        "const_duration_null_mean": round(null_mean, 4),
        "const_duration_null_ci95": [round(null_lo, 4), round(null_hi, 4)],
        "category": category,
    }


def run_f02(
    ec1_dedup: list[dict[str, Any]],
    s01_rows: list[dict[str, Any]],
    s02_rows: list[dict[str, Any]],
    seed: int = 20261225,
) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    ec2_rows = [r for r in s01_rows if r["clan"] == "EC2" and r["icis"]]

    def build_panel(use_late_only: bool) -> dict[str, Any]:
        clans: dict[str, list[dict[str, Any]]] = {
            "EC1": [
                r for r in ec1_dedup
                if 3 <= r["nc"] <= 14 and (not use_late_only or r["date"] >= "2011-01-01")
            ],
            "EC2": [
                r for r in ec2_rows
                if 3 <= r["nc"] <= 14 and (not use_late_only or r["date"] >= "2012-06-02")
            ],
        }
        for cl in PACIFIC_CLANS:
            clans[cl] = [
                r for r in s02_rows
                if r["clan"] == cl and 3 <= r["nc"] <= 14 and r["date"]
                and (not use_late_only or r["date"] >= S02_CUTOFFS[cl])
            ]
        out = {}
        for cl in ("EC1", "EC2") + PACIFIC_CLANS:
            rec = _clan_menzerath(clans[cl], rng)
            rec["ocean"] = "Caribbean" if cl in ("EC1", "EC2") else "Pacific"
            out[cl] = rec
        return out

    late_panel = build_panel(use_late_only=True)
    full_panel = build_panel(use_late_only=False)

    # REG regional breakdown (post-cutoff and full dataset)
    def reg_regions(use_late_only: bool) -> dict[str, Any]:
        reg_all = [
            r for r in s02_rows
            if r["clan"] == "REG" and 3 <= r["nc"] <= 14 and r["date"]
            and (not use_late_only or r["date"] >= S02_CUTOFFS["REG"])
        ]
        out: dict[str, Any] = {"ALL": _clan_menzerath(reg_all, rng)}
        high_corr = [r for r in reg_all if r["within_clan_corr"] is not None and r["within_clan_corr"] >= 0.2]
        out["WCC_GE_0.2"] = _clan_menzerath(high_corr, rng)
        for loc in ("GAL", "CHL_N", "PNG", "TON"):
            sub = [r for r in reg_all if r["loc"] == loc]
            if len(sub) >= 10:
                out[loc] = _clan_menzerath(sub, rng)
        return out

    reg_late = reg_regions(use_late_only=True)
    reg_full = reg_regions(use_late_only=False)
    reg_dev_gal = _clan_menzerath(
        [
            r for r in s02_rows
            if r["clan"] == "REG" and r["loc"] == "GAL" and 3 <= r["nc"] <= 14
            and r["date"] and r["date"] < S02_CUTOFFS["REG"]
        ],
        rng,
    )

    nontrivial = [cl for cl, v in late_panel.items() if v["category"] == "non_trivial_compression"]
    return {
        "finding": "f02_menzerath_by_clan",
        "ec2_ocean": "Caribbean",
        "n_clans": 9,
        "post_cutoff_clans": late_panel,
        "all_dates_clans": full_panel,
        "non_trivial_clans_post_cutoff": nontrivial,
        "reg_by_region_post_cutoff": reg_late,
        "reg_by_region_all_dates": reg_full,
        "reg_dev_gal": reg_dev_gal,
    }
