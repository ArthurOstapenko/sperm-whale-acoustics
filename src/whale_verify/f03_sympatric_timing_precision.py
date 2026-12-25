"""Finding 3: Sympatric timing precision in Galapagos (GAL:REG vs GAL:PO).

Measures second-difference timing irregularity (jitter percent) and standard CV
on fine-resolution regular codas (excluding 5 ms and 12.5 ms coarse-grid rows)
within the matched tempo window of GAL:PO (10th to 90th percentile of mean ICI).
Uses date-clustered bootstrap 95% confidence intervals.
No human-musician comparisons and no oscillator claims.
"""
from __future__ import annotations

import collections
import math
from typing import Any

import numpy as np

from .loaders import S02_CUTOFFS


def _is_regular(icis: list[float]) -> bool:
    core = icis[:-1]
    return len(core) >= 4 and (max(core) / min(core)) <= 1.45


def _jitter_pct(icis: list[float]) -> float:
    a = np.array(icis[:-1], dtype=float)
    dd = a[2:] - 2.0 * a[1:-1] + a[:-2]
    return float(100.0 * math.sqrt(float(np.mean(dd ** 2)) / 6.0) / float(np.mean(a)))


def _cv_pct(icis: list[float]) -> float:
    a = np.array(icis[:-1], dtype=float)
    return float(100.0 * float(np.std(a, ddof=1)) / float(np.mean(a)))


def _compare_pair(
    reg_rs: list[dict[str, Any]],
    po_rs: list[dict[str, Any]],
    rng: np.random.Generator,
    n_boot: int = 4000,
) -> dict[str, Any]:
    reg_clean = [r for r in reg_rs if _is_regular(r["icis"]) and not (r["is_5ms"] or r["is_12p5ms"])]
    po_clean = [r for r in po_rs if _is_regular(r["icis"]) and not (r["is_5ms"] or r["is_12p5ms"])]

    po_tempos = [float(np.mean(r["icis"][:-1])) for r in po_clean]
    lo_t, hi_t = [float(x) for x in np.percentile(po_tempos, [10, 90])]

    reg_m = [r for r in reg_clean if lo_t <= float(np.mean(r["icis"][:-1])) <= hi_t]
    po_m = [r for r in po_clean if lo_t <= float(np.mean(r["icis"][:-1])) <= hi_t]

    def by_date_vals(rs: list[dict[str, Any]], fn) -> list[np.ndarray]:
        grp: dict[str, list[float]] = collections.defaultdict(list)
        for r in rs:
            grp[r["date"]].append(fn(r["icis"]))
        return [np.array(grp[d], dtype=float) for d in sorted(grp)]

    r_j = by_date_vals(reg_m, _jitter_pct)
    p_j = by_date_vals(po_m, _jitter_pct)
    r_c = by_date_vals(reg_m, _cv_pct)
    p_c = by_date_vals(po_m, _cv_pct)

    obs_rj = float(np.median(np.concatenate(r_j)))
    obs_pj = float(np.median(np.concatenate(p_j)))
    obs_ratio = obs_pj / obs_rj

    obs_rc = float(np.median(np.concatenate(r_c)))
    obs_pc = float(np.median(np.concatenate(p_c)))
    obs_cv_ratio = obs_pc / obs_rc

    b_rj = np.empty(n_boot, dtype=float)
    b_pj = np.empty(n_boot, dtype=float)
    b_rat = np.empty(n_boot, dtype=float)
    b_cvrat = np.empty(n_boot, dtype=float)
    nr, np_ = len(r_j), len(p_j)
    for i in range(n_boot):
        ir = rng.integers(0, nr, size=nr)
        ip = rng.integers(0, np_, size=np_)
        mr = float(np.median(np.concatenate([r_j[j] for j in ir])))
        mp = float(np.median(np.concatenate([p_j[j] for j in ip])))
        b_rj[i], b_pj[i], b_rat[i] = mr, mp, mp / mr
        cr = float(np.median(np.concatenate([r_c[j] for j in ir])))
        cp = float(np.median(np.concatenate([p_c[j] for j in ip])))
        b_cvrat[i] = cp / cr

    p_gt_1 = float((1 + np.sum(b_rat <= 1.0)) / (n_boot + 1))
    return {
        "tempo_window_ms": [round(lo_t * 1000.0, 2), round(hi_t * 1000.0, 2)],
        "reg_n_codas": int(len(reg_m)),
        "reg_n_dates": int(nr),
        "reg_median_tempo_ms": round(float(np.median([np.mean(r["icis"][:-1]) * 1000.0 for r in reg_m])), 2),
        "reg_jitter_pct": round(obs_rj, 3),
        "reg_jitter_ci95": [round(float(x), 3) for x in np.percentile(b_rj, [2.5, 97.5])],
        "reg_cv_pct": round(obs_rc, 3),
        "po_n_codas": int(len(po_m)),
        "po_n_dates": int(np_),
        "po_median_tempo_ms": round(float(np.median([np.mean(r["icis"][:-1]) * 1000.0 for r in po_m])), 2),
        "po_jitter_pct": round(obs_pj, 3),
        "po_jitter_ci95": [round(float(x), 3) for x in np.percentile(b_pj, [2.5, 97.5])],
        "po_cv_pct": round(obs_pc, 3),
        "jitter_ratio_po_over_reg": round(obs_ratio, 3),
        "jitter_ratio_ci95": [round(float(x), 3) for x in np.percentile(b_rat, [2.5, 97.5])],
        "cv_ratio_po_over_reg": round(obs_cv_ratio, 3),
        "cv_ratio_ci95": [round(float(x), 3) for x in np.percentile(b_cvrat, [2.5, 97.5])],
        "p_ratio_gt_1": round(p_gt_1, 5),
        "reg_coarse_dropped": int(sum(1 for r in reg_rs if _is_regular(r["icis"]) and (r["is_5ms"] or r["is_12p5ms"]))),
        "po_coarse_dropped": int(sum(1 for r in po_rs if _is_regular(r["icis"]) and (r["is_5ms"] or r["is_12p5ms"]))),
    }


def run_f03(s02_rows: list[dict[str, Any]], seed: int = 20261225) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    reg_post = [
        r for r in s02_rows
        if r["clan"] == "REG" and r["loc"] == "GAL" and r["date"] and r["date"] >= S02_CUTOFFS["REG"]
    ]
    po_post = [
        r for r in s02_rows
        if r["clan"] == "PO" and r["loc"] == "GAL" and r["date"] and r["date"] >= S02_CUTOFFS["PO"]
    ]
    reg_all = [r for r in s02_rows if r["clan"] == "REG" and r["loc"] == "GAL" and r["date"]]
    po_all = [r for r in s02_rows if r["clan"] == "PO" and r["loc"] == "GAL" and r["date"]]

    return {
        "finding": "f03_sympatric_timing_precision",
        "gal_post_cutoff": _compare_pair(reg_post, po_post, rng),
        "gal_all_dates": _compare_pair(reg_all, po_all, rng),
    }
