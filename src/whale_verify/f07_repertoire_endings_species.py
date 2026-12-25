"""Finding 7: Zipf slope vs rhythm dimensionality (C14), endings negative result,
Mediterranean sperm-whale vs dolphin click separation (C59), and optional C11 IBD check.

Strictly excludes C59 modal-trim eta^2 = 0.98 and 33/33 snr vs p2/p1 claims.
"""
from __future__ import annotations

import collections
import csv
import itertools
import json
import math
from pathlib import Path
from statistics import median
from typing import Any

import numpy as np
from scipy.signal import butter, find_peaks, hilbert, sosfiltfilt
from scipy.stats import fisher_exact

from .loaders import PACIFIC_CLANS, S02_CUTOFFS, select_primary_tag_per_date


# --- 7a: Zipf slope vs rhythm dimensionality (C14) ---

def _resample4_log(icis: list[float]) -> np.ndarray:
    x = np.array(icis, dtype=float)
    pos = np.linspace(0.0, len(x) - 1.0, 4)
    return np.log(np.interp(pos, np.arange(len(x), dtype=float), x))


def _pca_pr(x: np.ndarray) -> tuple[float, float]:
    xc = x - x.mean(axis=0, keepdims=True)
    cov = np.cov(xc, rowvar=False)
    ev = np.maximum(np.linalg.eigvalsh(cov), 0.0)[::-1]
    s1 = float(ev.sum())
    s2 = float(np.sum(ev ** 2))
    if s2 <= 0.0:
        return 0.0, 0.0
    return float((s1 ** 2) / s2), float(ev[0] / s1)


def _zipf_alpha(seq: list[str]) -> float | None:
    cnt = np.array(sorted(collections.Counter(seq).values(), reverse=True), dtype=float)
    if len(cnt) < 5:
        return None
    k = min(len(cnt), 25)
    ranks = np.arange(1, k + 1, dtype=float)
    return float(-np.polyfit(np.log(ranks), np.log(cnt[:k]), 1)[0])


def _perm_p_corr(x: np.ndarray, y: np.ndarray, rng: np.random.Generator) -> float:
    obs = float(np.corrcoef(x, y)[0, 1])
    if len(x) <= 7:
        ge = 0
        tot = 0
        for p in itertools.permutations(range(len(x))):
            tot += 1
            r = float(np.corrcoef(x, y[list(p)])[0, 1])
            if r <= obs + 1e-12:
                ge += 1
        return float(ge / tot)
    n_mc = 10000
    ge = sum(1 for _ in range(n_mc) if float(np.corrcoef(x, rng.permutation(y))[0, 1]) <= obs + 1e-12)
    return float((1 + ge) / (n_mc + 1))


def run_f07a_zipf_dim(
    ec1_dedup: list[dict[str, Any]],
    s01_rows: list[dict[str, Any]],
    s02_rows: list[dict[str, Any]],
    rng: np.random.Generator,
) -> dict[str, Any]:
    ec2_rows = [r for r in s01_rows if r["clan"] == "EC2" and r["icis"]]

    def compute_panel(use_late_only: bool) -> dict[str, Any]:
        clans: dict[str, list[dict[str, Any]]] = {
            "EC1": [r for r in ec1_dedup if 3 <= r["nc"] <= 10 and (not use_late_only or r["date"] >= "2011-01-01")],
            "EC2": [r for r in ec2_rows if 3 <= r["nc"] <= 10 and (not use_late_only or r["date"] >= "2012-06-02")],
        }
        for cl in PACIFIC_CLANS:
            clans[cl] = [
                r for r in s02_rows
                if r["clan"] == cl and 3 <= r["nc"] <= 14 and r["date"]
                and (not use_late_only or r["date"] >= S02_CUTOFFS[cl])
            ]
        table = {}
        for cl, rs in sorted(clans.items()):
            r5 = [r for r in rs if r["nc"] >= 5]
            x4 = np.array([_resample4_log(r["icis"]) for r in r5], dtype=float)
            pr, pc1 = _pca_pr(x4)
            za = _zipf_alpha([r["coda_type"] for r in rs if r["coda_type"]])
            table[cl] = {
                "n_all": len(rs),
                "n_5p": len(r5),
                "pr_r4": round(pr, 4),
                "pc1_r4": round(pc1, 4),
                "zipf_alpha": round(za, 4) if za is not None else None,
            }
        s02_names = list(PACIFIC_CLANS)
        x7 = np.array([table[c]["pr_r4"] for c in s02_names])
        y7 = np.array([table[c]["zipf_alpha"] for c in s02_names])
        all_names = sorted(table)
        x9 = np.array([table[c]["pr_r4"] for c in all_names])
        y9 = np.array([table[c]["zipf_alpha"] for c in all_names])
        return {
            "clans": table,
            "s02_only_7_clans": {
                "r_zipf_pr": round(float(np.corrcoef(x7, y7)[0, 1]), 4),
                "p_exact_one_sided": round(_perm_p_corr(x7, y7, rng), 5),
            },
            "all_9_clans": {
                "r_zipf_pr": round(float(np.corrcoef(x9, y9)[0, 1]), 4),
                "p_perm_one_sided": round(_perm_p_corr(x9, y9, rng), 5),
            },
        }

    return {
        "post_cutoff": compute_panel(use_late_only=True),
        "all_dates": compute_panel(use_late_only=False),
    }


# --- 7b: Endings negative result ---

def _opening_pace(gaps: list[float]) -> float | None:
    q = gaps[:8]
    if len(q) < 8 or min(q) < 0.015 - 1e-8 or max(q[:2]) > 0.23 + 1e-7:
        return None
    k = 1 if q[1] > q[0] else 0
    pace = median(q[k + 1:k + 7] if q[k] >= 0.1 - 1e-10 else q[:6])
    return pace if 0.030 <= pace <= 0.060 else None


def _trigger_info(gaps: list[float], pace: float) -> dict[str, Any] | None:
    k = next((i + 1 for i in range(7, len(gaps)) if gaps[i] >= 0.100), None)
    if k is None:
        return None
    rem = len(gaps) - k
    return {
        "k": k,
        "rem": rem,
        "hit_le2": int(rem <= 2),
        "stop_now": int(rem == 0),
        "elapsed": sum(gaps[:k]),
    }


def _sigmoid(z: float) -> float:
    if z >= 0.0:
        ez = math.exp(-z)
        return 1.0 / (1.0 + ez)
    ez = math.exp(z)
    return ez / (1.0 + ez)


def _fit_logistic(x: np.ndarray, y: np.ndarray, lam: float = 1e-2, max_iter: int = 50):
    mu = x.mean(axis=0)
    sd = np.maximum(x.std(axis=0), 1e-9)
    xs = np.column_stack([np.ones(len(x)), (x - mu) / sd])
    w = np.zeros(xs.shape[1], dtype=float)
    for _ in range(max_iter):
        z = xs @ w
        p = np.array([_sigmoid(float(v)) for v in z], dtype=float)
        wt = np.maximum(p * (1.0 - p), 1e-12)
        g = xs.T @ (p - y)
        h = (xs * wt[:, None]).T @ xs
        g[1:] += lam * w[1:]
        h[1:, 1:] += lam * np.eye(len(w) - 1)
        step = np.linalg.solve(h, g)
        w = w - step
        if float(np.max(np.abs(step))) < 1e-9:
            break
    return w, mu, sd


def _pred_logistic(model, x: np.ndarray) -> np.ndarray:
    w, mu, sd = model
    xs = np.column_stack([np.ones(len(x)), (x - mu) / sd])
    return np.array([_sigmoid(float(v)) for v in (xs @ w)], dtype=float)


def _extract_stop_features(rows: list[dict[str, Any]]) -> list[tuple[str, float, float, float, int]]:
    out = []
    for r in rows:
        icis = r.get("icis") or []
        if len(icis) < 8:
            continue
        pace = _opening_pace(icis)
        if pace is None:
            continue
        ti = _trigger_info(icis, pace)
        if ti is None:
            continue
        k = ti["k"]
        out.append((
            str(r.get("date", "")),
            pace * 1000.0,
            icis[k - 2] * 1000.0,
            icis[k - 1] * 1000.0,
            ti["stop_now"],
        ))
    return out


def run_f07b_endings(
    s13_rows: list[dict[str, Any]],
    swd_rows: list[dict[str, Any]],
    rng: np.random.Generator,
    s02_rows: list[dict[str, Any]] | None = None,
    s03_rows: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    # Check 1: next_ci restart audit on deduplicated S13 primary tags
    _, s13_prim = select_primary_tag_per_date(s13_rows)
    by_rec: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for r in s13_prim:
        by_rec[r["rec"]].append(r)

    trigs = []
    for rec, items in by_rec.items():
        items.sort(key=lambda x: (x["ts"], x["line_no"]))
        prev_any: dict[str, Any] | None = None
        for r in items:
            r_end = r["ts"] + sum(r["icis"])
            prev_gap = (r["ts"] - (prev_any["ts"] + sum(prev_any["icis"]))) if prev_any else None
            prev_same_w = (prev_any["whale"] == r["whale"]) if (prev_any and r["whale"]) else None
            prev_dur = prev_any["dur"] if prev_any else None
            prev_any = r
            r["_prev_gap"] = prev_gap
            r["_prev_same_w"] = prev_same_w
            r["_prev_dur"] = prev_dur
            r["_end"] = r_end
        last_idx: dict[str, int] = {}
        for i in range(len(items) - 1, -1, -1):
            r = items[i]
            w = r["whale"]
            if w and w in last_idx:
                ci = items[last_idx[w]]["ts"] - r["_end"]
                r["_next_ci"] = ci if ci > 0 else None
            else:
                r["_next_ci"] = None
            if w:
                last_idx[w] = i
        for r in items:
            if len(r["icis"]) < 8:
                continue
            pace = _opening_pace(r["icis"])
            if pace is None:
                continue
            ti = _trigger_info(r["icis"], pace)
            if ti is not None:
                trigs.append((r, pace, ti))

    # Context independence: does rem == 0 or rem <= 2 depend on prior context?
    ctx_rows = [(r, ti) for r, _p, ti in trigs if r["_prev_gap"] is not None and r["_prev_gap"] <= 30.0]
    y_stop = np.array([ti["stop_now"] for _, ti in ctx_rows], dtype=float)
    y_le2 = np.array([ti["hit_le2"] for _, ti in ctx_rows], dtype=float)
    y_rem = np.array([ti["rem"] for _, ti in ctx_rows], dtype=float)
    p_gap = np.array([r["_prev_gap"] for r, _ in ctx_rows], dtype=float)
    p_dur = np.array([r["_prev_dur"] for r, _ in ctx_rows], dtype=float)
    p_same = np.array([1.0 if r["_prev_same_w"] else 0.0 for r, _ in ctx_rows], dtype=float)
    ctx_dates = [r["date"] for r, _ in ctx_rows]

    def perm_r(x: np.ndarray, y: np.ndarray, n_perm: int = 5000) -> dict[str, Any]:
        if len(x) < 10 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
            return {"n": int(len(x)), "r": None, "p_two_sided": None}
        obs = float(np.corrcoef(x, y)[0, 1])
        ge = sum(1 for _ in range(n_perm) if abs(float(np.corrcoef(x, rng.permutation(y))[0, 1])) >= abs(obs) - 1e-12)
        return {"n": int(len(x)), "r": round(obs, 4), "p_two_sided": round((1 + ge) / (n_perm + 1), 4)}

    def date_cluster_diff(flag: np.ndarray, y: np.ndarray, dates: list[str], n_boot: int = 2000) -> dict[str, Any]:
        by_d: dict[str, list[tuple[float, float]]] = collections.defaultdict(list)
        for f, yv, d in zip(flag, y, dates):
            by_d[d].append((float(f), float(yv)))
        keys = sorted(by_d)
        per_d = []
        for d in keys:
            a1 = [yv for f, yv in by_d[d] if f == 1.0]
            a0 = [yv for f, yv in by_d[d] if f == 0.0]
            if a1 and a0:
                per_d.append({"date": d, "n1": len(a1), "n0": len(a0), "rate1": round(float(np.mean(a1)), 3), "rate0": round(float(np.mean(a0)), 3)})
        # Pooled difference + date-clustered bootstrap CI
        groups = [np.array(by_d[d], dtype=float) for d in keys]
        all_g = np.vstack(groups)
        def diff_of(m: np.ndarray) -> float | None:
            m1 = m[m[:, 0] == 1.0, 1]
            m0 = m[m[:, 0] == 0.0, 1]
            if len(m1) == 0 or len(m0) == 0:
                return None
            return float(m1.mean() - m0.mean())
        obs = diff_of(all_g)
        boots = []
        for _ in range(n_boot):
            idx = rng.integers(0, len(groups), size=len(groups))
            dv = diff_of(np.vstack([groups[i] for i in idx]))
            if dv is not None:
                boots.append(dv)
        lo, hi = [float(v) for v in np.percentile(boots, [2.5, 97.5])]
        return {
            "n_dates_total": len(keys),
            "n_dates_both_classes": len(per_d),
            "diff_rate_same_minus_diff": round(obs, 4) if obs is not None else None,
            "date_cluster_ci95": [round(lo, 4), round(hi, 4)],
            "by_date_both_classes": per_d,
        }

    ok_next = [r["_next_ci"] for r, _p, ti in trigs if r["_next_ci"] is not None]
    short_restarts = sum(1 for x in ok_next if x < 1.0)

    # Check 2: exact interval bit-identity between S01 SWD and S13
    swd_by_key = collections.defaultdict(list)
    for r in swd_rows:
        if r["ts"] is not None and r["icis"]:
            swd_by_key[(r["rec"], r["nc"])].append(r)
    matched = 0
    exact_id = 0
    for r in s13_rows:
        if not r["icis"]:
            continue
        for q in swd_by_key.get((r["rec"], r["nc"]), []):
            if q["ts"] is not None and abs(q["ts"] - r["ts"]) <= 0.02:
                matched += 1
                if all(abs(a - b) == 0.0 for a, b in zip(q["icis"], r["icis"])):
                    exact_id += 1
                break

    # Check 3: deceleration-stop transfer (B0 constant vs B1 g_trig vs B2 pace+g_prev+g_trig)
    transfer_res: dict[str, Any] = {}
    if s02_rows is not None and s03_rows is not None:
        dom_tr = _extract_stop_features([r for r in s13_prim if r["date"] <= "2015-03-31"])
        pac_all = _extract_stop_features(s02_rows)
        pac_dates = sorted({x[0] for x in pac_all if x[0]})
        half = len(pac_dates) // 2
        pac_dev_d = set(pac_dates[:half])
        pac_hold_d = set(pac_dates[half:])
        pac_dev = [x for x in pac_all if x[0] in pac_dev_d]
        pac_hold = [x for x in pac_all if x[0] in pac_hold_d]
        gal_hold = _extract_stop_features(s03_rows)
        train = dom_tr + pac_dev
        y_tr = np.array([x[4] for x in train], dtype=float)
        b0_rate = float(y_tr.mean())
        m_b1 = _fit_logistic(np.array([[x[3]] for x in train], dtype=float), y_tr)
        m_b2 = _fit_logistic(np.array([[x[1], x[2], x[3]] for x in train], dtype=float), y_tr)

        def eval_split(items):
            if not items:
                return None
            ys = np.array([x[4] for x in items], dtype=float)
            p0 = np.full(len(ys), b0_rate)
            p1 = _pred_logistic(m_b1, np.array([[x[3]] for x in items], dtype=float))
            p2 = _pred_logistic(m_b2, np.array([[x[1], x[2], x[3]] for x in items], dtype=float))
            b0 = float(np.mean((p0 - ys) ** 2))
            b1 = float(np.mean((p1 - ys) ** 2))
            b2 = float(np.mean((p2 - ys) ** 2))
            return {
                "n": int(len(items)),
                "stop_now_rate": round(float(ys.mean()), 4),
                "brier_b0_const": round(b0, 4),
                "brier_b1_gt": round(b1, 4),
                "brier_b2_full": round(b2, 4),
                "gain_b1_minus_b2": round(b1 - b2, 4),
            }

        transfer_res = {
            "n_train": len(train),
            "pacific_holdout": eval_split(pac_hold),
            "galapagos_s03": eval_split(gal_hold),
        }

    return {
        "s13_primary_triggered": int(len(trigs)),
        "s13_next_ci_ok": int(len(ok_next)),
        "s13_short_restarts_lt_1s": int(short_restarts),
        "s13_median_next_ci_s": round(float(median(ok_next)), 3) if ok_next else None,
        "prior_context_tests": {
            "n_with_prior_le_30s": int(len(ctx_rows)),
            "prev_gap_vs_rem": perm_r(p_gap, y_rem),
            "prev_gap_vs_stop_now": perm_r(p_gap, y_stop),
            "prev_dur_vs_rem": perm_r(p_dur, y_rem),
            "prev_same_whale_vs_stop_now": perm_r(p_same, y_stop),
            "prev_same_whale_vs_stop_now_date_cluster": date_cluster_diff(p_same, y_stop, ctx_dates),
            "prev_same_whale_vs_hit_le2": perm_r(p_same, y_le2),
            "prev_same_whale_vs_hit_le2_date_cluster": date_cluster_diff(p_same, y_le2, ctx_dates),
        },
        "deceleration_stop_transfer": transfer_res,
        "swd_vs_s13_matched_codas": int(matched),
        "swd_vs_s13_exact_identical_icis": int(exact_id),
        "swd_vs_s13_exact_fraction": round(exact_id / max(matched, 1), 4),
    }


# --- 7d: Optional C11 within-clan spatial IBD audit ---

def _haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2.0) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2.0) ** 2
    return 2.0 * 6371.0 * math.asin(min(1.0, math.sqrt(a)))


def _jsd_base2(p: dict[str, float] | None, q: dict[str, float] | None) -> float:
    if not p or not q:
        return float("nan")
    out = 0.0
    for k in set(p) | set(q):
        pk, qk = p.get(k, 0.0), q.get(k, 0.0)
        mk = 0.5 * (pk + qk)
        if pk > 0.0:
            out += 0.5 * pk * math.log2(pk / mk)
        if qk > 0.0:
            out += 0.5 * qk * math.log2(qk / mk)
    return out


def _partial_r(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> float:
    if len(x) < 10:
        return float("nan")
    A = np.column_stack([np.ones(len(z)), z])
    rx = x - A @ np.linalg.lstsq(A, x, rcond=None)[0]
    ry = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    if np.std(rx) < 1e-12 or np.std(ry) < 1e-12:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def _date_vec(rows: list[dict[str, Any]]) -> np.ndarray:
    rs = [r["icis"][k] / (r["icis"][k] + r["icis"][k + 1]) for r in rows for k in range(len(r["icis"]) - 1)]
    hr, _ = np.histogram(rs, bins=16, range=(0.15, 0.85))
    hr = hr / max(1, hr.sum())
    hn, _ = np.histogram([r["nc"] for r in rows], bins=10, range=(3, 13))
    hn = hn / max(1, hn.sum())
    hd, _ = np.histogram([math.log(r["dur"]) for r in rows], bins=8, range=(-1.6, 1.0))
    hd = hd / max(1, hd.sum())
    return np.concatenate([hr, hn, hd]).astype(float)


def run_f07d_c11_ibd(s02_rows: list[dict[str, Any]], seed: int = 20261225) -> dict[str, Any]:
    """Strict field-season-clustered and seed-stability check of within-clan IBD."""
    def eval_subset(rs: list[dict[str, Any]], exclude_low_wcc: bool) -> dict[str, Any]:
        by_cd: dict[tuple[str, str], list[dict[str, Any]]] = collections.defaultdict(list)
        for r in rs:
            if r["clan"] not in S02_CUTOFFS or not r["date"] or r["lat"] is None or r["lon"] is None:
                continue
            if not (3 <= r["nc"] <= 14):
                continue
            if exclude_low_wcc and r["within_clan_corr"] is not None and r["within_clan_corr"] < 0.2:
                continue
            by_cd[(r["clan"], r["date"])].append(r)

        dvecs = []
        for (cl, dt), sub in sorted(by_cd.items()):
            if len(sub) < 20:
                continue
            loc = collections.Counter(x["loc"] for x in sub).most_common(1)[0][0]
            yr = int(dt[:4])
            cts = [x["coda_type"] for x in sub if x["coda_type"]]
            prob = None
            if len(cts) >= 10:
                cc = collections.Counter(cts)
                prob = {k: v / len(cts) for k, v in cc.items()}
            dvecs.append({
                "cl": cl,
                "dt": dt,
                "season": f"{cl}:{loc}:{yr}",
                "yr": yr,
                "lat": float(np.median([x["lat"] for x in sub])),
                "lon": float(np.median([x["lon"] for x in sub])),
                "feat": _date_vec(sub),
                "prob": prob,
            })

        by_cl: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
        for dv in dvecs:
            by_cl[dv["cl"]].append(dv)

        # Build same-clan pairs with season indices
        pairs = []
        for cl, items in sorted(by_cl.items()):
            if len(items) < 4:
                continue
            for i in range(len(items)):
                for j in range(i + 1, len(items)):
                    a, b = items[i], items[j]
                    d_km = _haversine_km(a["lat"], a["lon"], b["lat"], b["lon"])
                    ld = math.log10(d_km + 10.0)
                    dy = abs(a["yr"] - b["yr"])
                    l1 = float(np.sum(np.abs(a["feat"] - b["feat"])))
                    jsd = _jsd_base2(a["prob"], b["prob"])
                    pairs.append((cl, a["season"], b["season"], ld, dy, l1, jsd))

        def fe_stats(plist):
            g: dict[str, list] = collections.defaultdict(list)
            for p in plist:
                g[p[0]].append(p)
            ld, dy, l1, ldj, dyj, jsd = [], [], [], [], [], []
            for cl, vs in g.items():
                if len(vs) < 5:
                    continue
                mld = sum(v[3] for v in vs) / len(vs)
                mdy = sum(v[4] for v in vs) / len(vs)
                ml1 = sum(v[5] for v in vs) / len(vs)
                for v in vs:
                    ld.append(v[3] - mld)
                    dy.append(v[4] - mdy)
                    l1.append(v[5] - ml1)
                vsj = [v for v in vs if math.isfinite(v[6])]
                if len(vsj) >= 5:
                    mldj = sum(v[3] for v in vsj) / len(vsj)
                    mdyj = sum(v[4] for v in vsj) / len(vsj)
                    mjsd = sum(v[6] for v in vsj) / len(vsj)
                    for v in vsj:
                        ldj.append(v[3] - mldj)
                        dyj.append(v[4] - mdyj)
                        jsd.append(v[6] - mjsd)
            pr_l1_d = _partial_r(np.array(ld), np.array(l1), np.array(dy))
            pr_l1_t = _partial_r(np.array(dy), np.array(l1), np.array(ld))
            pr_j_d = _partial_r(np.array(ldj), np.array(jsd), np.array(dyj))
            pr_j_t = _partial_r(np.array(dyj), np.array(jsd), np.array(ldj))
            return pr_l1_d, pr_l1_t, pr_j_d, pr_j_t

        obs_l1_d, obs_l1_t, obs_j_d, obs_j_t = fe_stats(pairs)

        # Field-season cluster bootstrap (resampling seasons within each clan)
        rng = np.random.default_rng(seed)
        seasons_by_cl = {cl: sorted({p[1] for p in pairs if p[0] == cl} | {p[2] for p in pairs if p[0] == cl}) for cl in by_cl}
        n_boot = 2000
        b_l1_d, b_j_d, b_l1_diff, b_j_diff = [], [], [], []
        for _ in range(n_boot):
            # Sample seasons with replacement, weight pairs by multiplicity of both endpoints
            mult: dict[str, int] = collections.Counter()
            for cl, ss in seasons_by_cl.items():
                if not ss:
                    continue
                for s in rng.choice(ss, size=len(ss), replace=True):
                    mult[str(s)] += 1
            sub_p = []
            for p in pairs:
                w = mult[p[1]] * mult[p[2]]
                if w > 0:
                    sub_p.extend([p] * min(w, 4))
            if len(sub_p) < 20:
                continue
            r1d, r1t, rjd, rjt = fe_stats(sub_p)
            if math.isfinite(r1d) and math.isfinite(rjd):
                b_l1_d.append(r1d)
                b_j_d.append(rjd)
                b_l1_diff.append(r1d - r1t)
                b_j_diff.append(rjd - rjt)

        # Seed stability check across 20 seeds (200 draws each)
        pass_seeds = 0
        for sd in range(20):
            rr = np.random.default_rng(1000 + sd)
            hits_l1 = 0
            hits_j = 0
            for _ in range(200):
                mult = collections.Counter()
                for cl, ss in seasons_by_cl.items():
                    if not ss:
                        continue
                    for s in rr.choice(ss, size=len(ss), replace=True):
                        mult[str(s)] += 1
                sub_p = [p for p in pairs for _ in range(min(mult[p[1]] * mult[p[2]], 4)) if mult[p[1]] * mult[p[2]] > 0]
                if len(sub_p) < 20:
                    continue
                r1d, _r1t, rjd, _rjt = fe_stats(sub_p)
                if r1d <= 0:
                    hits_l1 += 1
                if rjd <= 0:
                    hits_j += 1
            if (1 + hits_l1) / 201 < 0.01 and (1 + hits_j) / 201 < 0.01:
                pass_seeds += 1

        l1_ci = [float(x) for x in np.percentile(b_l1_d, [2.5, 97.5])]
        j_ci = [float(x) for x in np.percentile(b_j_d, [2.5, 97.5])]
        l1_p = float((1 + sum(x <= 0 for x in b_l1_d)) / (len(b_l1_d) + 1))
        j_p = float((1 + sum(x <= 0 for x in b_j_d)) / (len(b_j_d) + 1))
        return {
            "n_dates": len(dvecs),
            "n_seasons": sum(len(v) for v in seasons_by_cl.values()),
            "n_pairs": len(pairs),
            "pr_logD_L1": round(obs_l1_d, 4),
            "pr_dYr_L1": round(obs_l1_t, 4),
            "season_ci95_L1": [round(l1_ci[0], 4), round(l1_ci[1], 4)],
            "season_p_L1": round(l1_p, 5),
            "pr_logD_JSD": round(obs_j_d, 4),
            "pr_dYr_JSD": round(obs_j_t, 4),
            "season_ci95_JSD": [round(j_ci[0], 4), round(j_ci[1], 4)],
            "season_p_JSD": round(j_p, 5),
            "seed_pass_rate_20": round(pass_seeds / 20.0, 3),
        }

    late = [r for r in s02_rows if r["clan"] in S02_CUTOFFS and r["date"] and r["date"] >= S02_CUTOFFS[r["clan"]]]
    return {
        "post_cutoff_all": eval_subset(late, exclude_low_wcc=False),
        "post_cutoff_wcc_ge_0p2": eval_subset(late, exclude_low_wcc=True),
    }


def run_f07_csv_part(
    ec1_dedup: list[dict[str, Any]],
    s01_rows: list[dict[str, Any]],
    swd_rows: list[dict[str, Any]],
    s02_rows: list[dict[str, Any]],
    seed: int = 20261225,
) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    return {
        "finding": "f07_repertoire_endings_species",
        "c14_zipf_vs_dim": run_f07a_zipf_dim(ec1_dedup, s01_rows, s02_rows, rng),
        "endings_negative": run_f07b_endings(s13_rows=[r for r in []], swd_rows=swd_rows, rng=rng),
        "c11_ibd_audit": run_f07d_c11_ibd(s02_rows, seed=seed),
    }


# --- 7c: C59 sperm whale vs dolphin click separation (240 kHz FLACs) ---

def _find_modal_ipi(vals: list[float], half_w: float = 0.15) -> tuple[float, list[int]]:
    if not vals:
        return float("nan"), []
    arr = np.asarray(vals, dtype=float)
    grid = np.arange(2.0, 8.5, 0.04)
    best_g, best_c = float(np.median(arr)), 0
    for g in grid:
        c = int(np.sum(np.abs(arr - g) <= half_w))
        if c > best_c:
            best_c = c
            best_g = float(g)
    idx = [i for i, v in enumerate(vals) if abs(v - best_g) <= 0.25]
    if not idx:
        return float("nan"), []
    return float(np.median([vals[i] for i in idx])), idx


def run_f07c_c59_audio(c59_inputs_dir: Path, c59_study_path: Path) -> dict[str, Any]:
    """Re-verify sperm whale vs dolphin modal-IPI separation after removing
    contaminated dolphin controls and overlapping duplicate sperm whale clips.
    """
    import importlib.util

    spec = importlib.util.spec_from_file_location("c59_st", str(c59_study_path))
    assert spec is not None and spec.loader is not None
    st = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(st)

    ann_path = c59_inputs_dir / "2_CESCAB-annotation-table.txt"
    with ann_path.open(encoding="utf-8", errors="ignore", newline="") as f:
        ann_rows = list(csv.DictReader(f, delimiter="\t"))
    ann = {int(r["Selection"]): r for r in ann_rows}
    all_pm_spans = [
        (float(r["Begin Time (s)"]), float(r["End Time (s)"]), int(r["Selection"]))
        for r in ann_rows
        if r.get("Species", "").strip() == "Physeter macrocephalus"
    ]

    def b_t(s: int) -> float:
        return float(ann[s]["Begin Time (s)"])

    def e_t(s: int) -> float:
        return float(ann[s]["End Time (s)"])

    clips_meta = []
    for split in ("dev", "holdout"):
        man = json.loads((c59_inputs_dir / f"manifest_{split}.json").read_text(encoding="utf-8"))
        for kind in ("pm", "neg"):
            sub_dir = c59_inputs_dir / f"{split}_{kind}"
            for ent in man[kind]:
                sel = int(ent["selection"])
                clips_meta.append({
                    "split": split,
                    "kind": kind,
                    "sel": sel,
                    "filename": ent["filename"],
                    "path": sub_dir / ent["filename"],
                    "t0": b_t(sel),
                    "t1": e_t(sel),
                })

    # Detect contaminated dolphin controls overlapping any sperm whale annotation
    contaminated_neg = set()
    for cm in clips_meta:
        if cm["kind"] != "neg":
            continue
        ov = max((min(cm["t1"], pe) - max(cm["t0"], pb) for pb, pe, _ in all_pm_spans), default=0.0)
        if ov > 0.0:
            contaminated_neg.add(cm["sel"])

    # Deduplicate overlapping sperm whale clips (>= 50% of shorter clip)
    pm_list = sorted([cm for cm in clips_meta if cm["kind"] == "pm"], key=lambda x: (x["t0"], -(x["t1"] - x["t0"]), x["sel"]))
    dup_pm_removed = set()
    kept_pm = []
    for cm in pm_list:
        is_dup = False
        for prev in kept_pm:
            ov = min(cm["t1"], prev["t1"]) - max(cm["t0"], prev["t0"])
            shorter = min(cm["t1"] - cm["t0"], prev["t1"] - prev["t0"])
            if ov > 0 and shorter > 0 and (ov / shorter) >= 0.5:
                is_dup = True
                break
        if is_dup:
            dup_pm_removed.add(cm["sel"])
        else:
            kept_pm.append(cm)

    # Process every clean clip using C59's click extractor
    clean_clips = [
        cm for cm in clips_meta
        if (cm["kind"] == "pm" and cm["sel"] not in dup_pm_removed)
        or (cm["kind"] == "neg" and cm["sel"] not in contaminated_neg)
    ]

    pm_elig = pm_pass = 0
    neg_elig = neg_pass = 0
    pm_passed_times = []
    pm_failed_times = []
    for cm in clean_clips:
        res = st.process_clip(cm["path"], cm["kind"])
        cs15 = [c for c in res["clicks"] if c["snr_db"] >= 15.0]
        if len(cs15) < 10:
            continue
        _mode, midx = _find_modal_ipi([c["tau_pos"] for c in cs15])
        passed = (len(midx) >= 8 and len(midx) / len(cs15) >= 0.35)
        if cm["kind"] == "pm":
            pm_elig += 1
            if passed:
                pm_pass += 1
                pm_passed_times.append(cm["t0"])
            else:
                pm_failed_times.append(cm["t0"])
        else:
            neg_elig += 1
            if passed:
                neg_pass += 1

    odds, p_two = fisher_exact([[pm_pass, pm_elig - pm_pass], [neg_pass, neg_elig - neg_pass]], alternative="two-sided")

    # Encounter-level count (10 min gap) for transparency
    all_pm_t = sorted(pm_passed_times + pm_failed_times)
    enc_count = 0
    prev_t = -1e9
    for t in all_pm_t:
        if t - prev_t > 600.0:
            enc_count += 1
        prev_t = t

    return {
        "n_raw_pm_clips": len(pm_list),
        "n_raw_neg_clips": sum(1 for cm in clips_meta if cm["kind"] == "neg"),
        "contaminated_neg_removed": sorted(contaminated_neg),
        "duplicate_pm_removed_count": len(dup_pm_removed),
        "duplicate_pm_removed_sels": sorted(dup_pm_removed),
        "clean_pm_eligible": pm_elig,
        "clean_pm_pass": pm_pass,
        "clean_pm_rate": round(pm_pass / max(pm_elig, 1), 4),
        "clean_neg_eligible": neg_elig,
        "clean_neg_pass": neg_pass,
        "clean_neg_rate": round(neg_pass / max(neg_elig, 1), 4),
        "fisher_odds_ratio": round(float(odds), 3),
        "fisher_p_two_sided": round(float(p_two), 5),
        "distinct_pm_encounters_10min_gap": enc_count,
    }
