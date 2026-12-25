"""Finding 1: Tempo stretches rhythm unevenly inside a single coda type.

Checks:
1. Dominica EC1 1+1+3 codas (fixed dates, deduplicated):
   - Within-coda correlation r(T_i, R_i) and adjacent-coda correlation r(T_i, R_{i+1}),
     where T = log(sum(ICIs)) and R = log((ICI1 + ICI2) / (ICI3 + ICI4)),
     centered within (whale, date), with date-clustered bootstrap 95% CIs and shuffle nulls.
   - Separate breakdown for 2014 to 2016 (chronological row order), 2010 (sorted rows caveat),
     and full EC1 2005 to 2016.
   - Focal-only check on deduplicated S13 (primary tag per date, Focal == 1.0, 1+1+3).
2. Pacific S02 within-type stretching (GAL:REG, PALI, RI, plus PO negative control):
   - Compare one-factor loading correlation r_pos and midIV slope centered within (date, coda_type)
     against a uniform-tempo-by-construction synthetic null.
"""
from __future__ import annotations

import collections
import math
from typing import Any

import numpy as np
from scipy.optimize import least_squares

from .loaders import S02_CUTOFFS


def _pairs_stats(
    groups: dict[str, list[np.ndarray]],
    rng: np.random.Generator,
    n_boot: int = 2000,
) -> dict[str, Any]:
    """Compute pooled correlation across date-keyed (T, R) arrays with date-cluster CI."""
    if not groups:
        return {"n_pairs": 0, "n_dates": 0, "r": None, "ci95": [None, None], "p_gt_0": None}
    keys = sorted(groups)
    mats = [np.vstack(groups[k]) for k in keys]
    all_m = np.vstack(mats)
    r_obs = float(np.corrcoef(all_m.T)[0, 1])
    k = len(mats)
    boots = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, k, size=k)
        s = np.vstack([mats[i] for i in idx])
        boots[b] = float(np.corrcoef(s.T)[0, 1])
    lo, hi = np.percentile(boots, [2.5, 97.5])
    p_gt = float((1 + np.sum(boots <= 0.0)) / (n_boot + 1))
    return {
        "n_pairs": int(len(all_m)),
        "n_dates": int(k),
        "r": round(r_obs, 4),
        "ci95": [round(float(lo), 4), round(float(hi), 4)],
        "p_gt_0": round(p_gt, 5),
    }


def _eval_113_subset(
    by_date: dict[str, list[tuple[int, str, list[float]]]],
    rng: np.random.Generator,
    n_shuf: int = 1000,
    n_boot: int = 2000,
) -> dict[str, Any]:
    def tempo(ic: list[float]) -> float:
        return math.log(sum(ic))

    def ratio(ic: list[float]) -> float:
        return math.log((ic[0] + ic[1]) / (ic[2] + ic[3]))

    same_coda: dict[str, list[np.ndarray]] = collections.defaultdict(list)
    adj_coda: dict[str, list[np.ndarray]] = collections.defaultdict(list)
    whale_seqs: list[tuple[str, list[list[float]]]] = []
    n_whales_used = 0
    for dt in sorted(by_date):
        wmap: dict[str, list[list[float]]] = collections.defaultdict(list)
        for _cn, wid, ic in sorted(by_date[dt], key=lambda x: x[0]):
            if wid and wid not in ("0", "UNID", "NA", "-1"):
                wmap[wid].append(ic)
        for wid, seq in wmap.items():
            if len(seq) < 4:
                continue
            n_whales_used += 1
            whale_seqs.append((dt, seq))
            sc = np.array([[tempo(x), ratio(x)] for x in seq], dtype=float)
            sc = sc - sc.mean(axis=0, keepdims=True)
            same_coda[dt].append(sc)
            ad = np.array([[tempo(x), ratio(y)] for x, y in zip(seq, seq[1:])], dtype=float)
            ad = ad - ad.mean(axis=0, keepdims=True)
            adj_coda[dt].append(ad)

    res_same = _pairs_stats(same_coda, rng, n_boot=n_boot)
    res_adj = _pairs_stats(adj_coda, rng, n_boot=n_boot)

    shuf_rs = np.empty(n_shuf, dtype=float)
    obs_adj = res_adj["r"] if res_adj["r"] is not None else 0.0
    for s in range(n_shuf):
        chunks = []
        for _dt, seq in whale_seqs:
            perm = [seq[i] for i in rng.permutation(len(seq))]
            ad = np.array([[tempo(x), ratio(y)] for x, y in zip(perm, perm[1:])], dtype=float)
            chunks.append(ad - ad.mean(axis=0, keepdims=True))
        m = np.vstack(chunks)
        shuf_rs[s] = float(np.corrcoef(m.T)[0, 1])
    p_shuf = float((1 + np.sum(shuf_rs >= obs_adj)) / (n_shuf + 1))

    return {
        "n_whale_days": int(n_whales_used),
        "within_coda_centered": res_same,
        "adjacent_coda_centered": res_adj,
        "adjacent_shuffle_null": {
            "n_shuffles": int(n_shuf),
            "mean_r": round(float(shuf_rs.mean()), 4),
            "ci95": [round(float(x), 4) for x in np.percentile(shuf_rs, [2.5, 97.5])],
            "p_one_sided": round(p_shuf, 5),
        },
    }


def _one_factor_loadings(z: np.ndarray) -> np.ndarray:
    cov = np.cov(z, rowvar=False)
    iu = np.triu_indices(len(cov), 1)
    eigvals, eigvecs = np.linalg.eigh(cov)
    x0 = eigvecs[:, -1] * math.sqrt(max(float(eigvals[-1]), 1e-9))
    sign = 1.0 if float(np.sum(x0)) >= 0.0 else -1.0
    sol = least_squares(lambda lam: (cov - np.outer(lam, lam))[iu], x0 * sign).x
    return sol / float(np.mean(sol))


def _slope(x: np.ndarray, y: np.ndarray) -> float:
    xc = x - float(np.mean(x))
    denom = float(xc @ xc)
    return float(xc @ (y - float(np.mean(y))) / denom) if denom > 1e-12 else 0.0


def _center_by_key(
    rs: list[dict[str, Any]],
    logs: list[np.ndarray],
    key_fn,
    min_group: int = 3,
) -> list[tuple[str, np.ndarray]]:
    grp: dict[tuple[Any, ...], list[np.ndarray]] = collections.defaultdict(list)
    for r, lv in zip(rs, logs):
        grp[key_fn(r)].append(lv)
    out = []
    for k, vals in grp.items():
        if len(vals) >= min_group:
            arr = np.vstack(vals)
            out.append((k[0], arr - arr.mean(axis=0, keepdims=True)))
    return out


def _pacific_stretch_stat(parts: list[tuple[str, np.ndarray]]) -> dict[str, Any]:
    if not parts:
        return {"n": 0, "r_pos": None, "mid_iv": None}
    z = np.vstack([p[1] for p in parts])
    load = _one_factor_loadings(z)
    r_pos = float(np.corrcoef(np.arange(z.shape[1]), load)[0, 1])
    mid = z[:, 1:-1].mean(axis=1)
    mid_iv = _slope(mid, z[:, 0] - z[:, -1])
    return {
        "n": int(len(z)),
        "r_pos": round(r_pos, 4),
        "mid_iv": round(mid_iv, 4),
        "loadings": [round(float(x), 4) for x in load],
    }


def _uniform_tempo_null(rs: list[dict[str, Any]]) -> list[np.ndarray]:
    by_type: dict[str, list[list[float]]] = collections.defaultdict(list)
    for r in rs:
        by_type[r["coda_type"]].append(r["icis"])
    med_prof = {t: np.median(np.array(vs, dtype=float), axis=0) for t, vs in by_type.items()}
    out = []
    for r in rs:
        prof = med_prof[r["coda_type"]]
        scale = sum(r["icis"]) / float(np.sum(prof))
        out.append(np.log(prof * scale))
    return out


def _gal_vs_po_cluster_diff(
    reg_rs: list[dict[str, Any]],
    po_rs: list[dict[str, Any]],
    key_fn,
    rng: np.random.Generator,
    n_boot: int = 2000,
) -> dict[str, Any]:
    def build_clusters(rs: list[dict[str, Any]]) -> list[np.ndarray]:
        by_dt: dict[str, list[np.ndarray]] = collections.defaultdict(list)
        for nc in (6, 7, 8):
            sub = [r for r in rs if r["nc"] == nc]
            logs = [np.log(np.array(r["icis"], dtype=float)) for r in sub]
            for dt, z in _center_by_key(sub, logs, key_fn):
                by_dt[dt].append(np.column_stack([z[:, 1:-1].mean(axis=1), z[:, 0] - z[:, -1]]))
        return [np.vstack(v) for v in by_dt.values() if v]

    def calc(cs: list[np.ndarray]) -> float:
        m = np.vstack(cs)
        return _slope(m[:, 0], m[:, 1])

    ca = build_clusters(reg_rs)
    cb = build_clusters(po_rs)
    obs = calc(ca) - calc(cb)
    boots = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        sa = [ca[j] for j in rng.integers(0, len(ca), size=len(ca))]
        sb = [cb[j] for j in rng.integers(0, len(cb), size=len(cb))]
        boots[i] = calc(sa) - calc(sb)
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return {
        "n_reg_dates": len(ca),
        "n_po_dates": len(cb),
        "diff_mid_iv": round(float(obs), 4),
        "ci95": [round(float(lo), 4), round(float(hi), 4)],
    }


def run_f01(
    ec1_dedup: list[dict[str, Any]],
    s13_primary: list[dict[str, Any]],
    s02_rows: list[dict[str, Any]],
    seed: int = 20261225,
) -> dict[str, Any]:
    rng = np.random.default_rng(seed)

    # 1a. Deduplicated Dominica EC1 1+1+3 codas (fixed dates, IDN whale labels)
    by_dt_2014: dict[str, list[tuple[int, str, list[float]]]] = collections.defaultdict(list)
    by_dt_2010: dict[str, list[tuple[int, str, list[float]]]] = collections.defaultdict(list)
    by_dt_all: dict[str, list[tuple[int, str, list[float]]]] = collections.defaultdict(list)
    for r in ec1_dedup:
        if r["coda_type"] != "1+1+3" or len(r["icis"]) != 4:
            continue
        item = (r["coda_num_int"], r["idn"], r["icis"])
        by_dt_all[r["date"]].append(item)
        if r["date"] >= "2011-01-01":
            by_dt_2014[r["date"]].append(item)
        elif "2010-01-23" <= r["date"] < "2011-01-01":
            by_dt_2010[r["date"]].append(item)

    ec1_2014 = _eval_113_subset(by_dt_2014, rng, n_shuf=1000, n_boot=2000)
    ec1_2010 = _eval_113_subset(by_dt_2010, rng, n_shuf=1000, n_boot=2000)
    ec1_all = _eval_113_subset(by_dt_all, rng, n_shuf=1000, n_boot=2000)

    # 1b. Focal-only verification on deduplicated S13 (primary tag per date)
    s13_focal_by_dt: dict[str, list[tuple[int, str, list[float]]]] = collections.defaultdict(list)
    for r in s13_primary:
        if r["focal"] != "1.0" or len(r["icis"]) != 4:
            continue
        if r["guy_type"] == "1+1+3" or r["dt_type"] == "1+1+3":
            wid = r["name"] or r["tag"]
            s13_focal_by_dt[r["date"]].append((int(round(r["ts"] * 1000)), wid, r["icis"]))
    s13_focal = _eval_113_subset(s13_focal_by_dt, rng, n_shuf=1000, n_boot=2000)

    # 1c. Pacific S02 within-type stretching (post-cutoff and full dataset)
    def run_pacific_panel(use_late_only: bool) -> dict[str, Any]:
        groups = {
            "GAL:REG": [
                r for r in s02_rows
                if r["clan"] == "REG" and r["loc"] == "GAL" and 5 <= r["nc"] <= 9
                and (not use_late_only or (r["date"] and r["date"] >= S02_CUTOFFS["REG"]))
            ],
            "PALI": [
                r for r in s02_rows
                if r["clan"] == "PALI" and 5 <= r["nc"] <= 9
                and (not use_late_only or (r["date"] and r["date"] >= S02_CUTOFFS["PALI"]))
            ],
            "RI": [
                r for r in s02_rows
                if r["clan"] == "RI" and 5 <= r["nc"] <= 9
                and (not use_late_only or (r["date"] and r["date"] >= S02_CUTOFFS["RI"]))
            ],
            "PO": [
                r for r in s02_rows
                if r["clan"] == "PO" and 5 <= r["nc"] <= 9
                and (not use_late_only or (r["date"] and r["date"] >= S02_CUTOFFS["PO"]))
            ],
        }
        d_only = lambda r: (r["date"],)
        d_type = lambda r: (r["date"], r["coda_type"])
        table = {}
        for name, n_clicks in [
            ("PO", 6), ("PO", 7), ("PO", 8),
            ("GAL:REG", 6), ("GAL:REG", 7), ("GAL:REG", 8),
            ("PALI", 7), ("RI", 6),
        ]:
            rs = [r for r in groups[name] if r["nc"] == n_clicks and r["date"] and r["coda_type"]]
            logs = [np.log(np.array(r["icis"], dtype=float)) for r in rs]
            s_d = _pacific_stretch_stat(_center_by_key(rs, logs, d_only))
            s_dt = _pacific_stretch_stat(_center_by_key(rs, logs, d_type))
            s_unif = _pacific_stretch_stat(_center_by_key(rs, _uniform_tempo_null(rs), d_only))
            table[f"{name}_{n_clicks}c"] = {
                "within_date": s_d,
                "within_date_and_type": s_dt,
                "uniform_tempo_null_by_date": s_unif,
            }
        diff_date = _gal_vs_po_cluster_diff(groups["GAL:REG"], groups["PO"], d_only, rng)
        diff_dt = _gal_vs_po_cluster_diff(groups["GAL:REG"], groups["PO"], d_type, rng)
        return {
            "cells": table,
            "gal_reg_minus_po_within_date": diff_date,
            "gal_reg_minus_po_within_date_and_type": diff_dt,
        }

    pac_late = run_pacific_panel(use_late_only=True)
    pac_full = run_pacific_panel(use_late_only=False)

    return {
        "finding": "f01_tempo_rhythm_stretch",
        "dominica_ec1_113": {
            "chronological_2014_2016": ec1_2014,
            "sorted_2010_caveat": ec1_2010,
            "all_2005_2016": ec1_all,
            "s13_primary_focal_only": s13_focal,
        },
        "pacific_within_type": {
            "post_cutoff": pac_late,
            "all_dates": pac_full,
        },
    }
