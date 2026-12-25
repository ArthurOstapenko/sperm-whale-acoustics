"""Finding 4: Near-synchronous coda onsets off Dominica (S13) vs negative result in S05.

Uses one primary tag per date in S13 (excluding sw119a/b duplicates and sw100a/b clock drift)
and a per-whale local circular jitter null (+/-2 s, plus +/-4 s sensitivity check).
For S05 (where SegmentWhale is an overlap-slot counter rather than whale identity), runs a
label-free onset-jitter test and verifies power using the exact same label-free test on S13.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from .loaders import S13_SPLIT_DATE, select_primary_tag_per_date, split_bouts


def _count_cross_whale_near(t: np.ndarray, w: np.ndarray, win: float = 0.25) -> int:
    order = np.argsort(t)
    ts, ws = t[order], w[order]
    total = 0
    n = len(ts)
    for i in range(n):
        ti, wi = ts[i], ws[i]
        for j in range(i + 1, n):
            if ts[j] - ti > win:
                break
            if ws[j] != wi:
                total += 1
    return total


def _count_label_free_near(t: np.ndarray, win: float = 0.25) -> int:
    ts = np.sort(t)
    total = 0
    n = len(ts)
    for i in range(n):
        ti = ts[i]
        for j in range(i + 1, n):
            if ts[j] - ti > win:
                break
            total += 1
    return total


def _s13_labeled_chorus(
    s13_primary: list[dict[str, Any]],
    jitter_s: float,
    rng: np.random.Generator,
    n_null: int = 1000,
    n_boot: int = 4000,
) -> dict[str, Any]:
    dates = sorted({r["date"] for r in s13_primary})
    per_date = []
    tot_obs = 0
    tot_null = 0.0
    hold_obs = 0
    hold_null = 0.0
    above = 0
    for d in dates:
        day_rows = [r for r in s13_primary if r["date"] == d]
        bouts = split_bouts(day_rows, key_fn=lambda r: r["tag"], ts_key="ts", gap_s=30.0, min_len=5)
        obs = 0
        nul = np.zeros(n_null, dtype=float)
        for b in bouts:
            w = np.array([r["whale"] for r in b])
            uniq_w = sorted(set(w))
            if len(uniq_w) < 2:
                continue
            t = np.array([r["ts"] for r in b], dtype=float)
            t0 = float(t.min())
            span = float(t.max() - t0 + 1.0)
            obs += _count_cross_whale_near(t, w, 0.25)
            masks = [w == x for x in uniq_w]
            for k in range(n_null):
                q = t.copy()
                for m in masks:
                    q[m] = t0 + (q[m] - t0 + rng.uniform(-jitter_s, jitter_s)) % span
                nul[k] += _count_cross_whale_near(q, w, 0.25)
        nm = float(nul.mean())
        rat = float(obs / nm) if nm > 0 else None
        p_val = float((1 + np.sum(nul >= obs)) / (n_null + 1))
        if obs > nm:
            above += 1
        tot_obs += obs
        tot_null += nm
        if d > S13_SPLIT_DATE:
            hold_obs += obs
            hold_null += nm
        per_date.append({
            "date": d,
            "split": "later" if d > S13_SPLIT_DATE else "earlier",
            "tag": day_rows[0]["tag"],
            "observed": int(obs),
            "null_mean": round(nm, 2),
            "ratio": round(rat, 2) if rat is not None else None,
            "p_one_sided": round(p_val, 4),
        })

    # Date-clustered bootstrap CI on pooled observed / null_mean ratio
    obs_arr = np.array([x["observed"] for x in per_date], dtype=float)
    nul_arr = np.array([x["null_mean"] for x in per_date], dtype=float)
    k = len(per_date)
    idx = rng.integers(0, k, size=(n_boot, k))
    boot_ratios = obs_arr[idx].sum(axis=1) / np.maximum(nul_arr[idx].sum(axis=1), 1e-9)
    lo, hi = [float(v) for v in np.percentile(boot_ratios, [2.5, 97.5])]

    later_idx = [i for i, x in enumerate(per_date) if x["split"] == "later"]
    lo_a, na_a = obs_arr[later_idx], nul_arr[later_idx]
    kl = len(later_idx)
    il = rng.integers(0, kl, size=(n_boot, kl))
    boot_later = lo_a[il].sum(axis=1) / np.maximum(na_a[il].sum(axis=1), 1e-9)
    llo, lhi = [float(v) for v in np.percentile(boot_later, [2.5, 97.5])]

    return {
        "jitter_half_width_s": jitter_s,
        "n_dates": int(k),
        "dates_above_null": int(above),
        "all_dates_observed": int(tot_obs),
        "all_dates_null_mean": round(tot_null, 2),
        "all_dates_ratio": round(float(tot_obs / max(tot_null, 1e-9)), 3),
        "all_dates_ratio_ci95": [round(lo, 3), round(hi, 3)],
        "later_dates_observed": int(hold_obs),
        "later_dates_null_mean": round(hold_null, 2),
        "later_dates_ratio": round(float(hold_obs / max(hold_null, 1e-9)), 3),
        "later_dates_ratio_ci95": [round(llo, 3), round(lhi, 3)],
        "per_date": per_date,
    }


def _label_free_chorus_test(
    rows: list[dict[str, Any]],
    key_fn,
    jitter_s: float,
    rng: np.random.Generator,
    n_null: int = 500,
) -> dict[str, Any]:
    """Label-free onset synchrony test (works on S05 without trusting SegmentWhale)."""
    bouts = split_bouts(rows, key_fn=key_fn, ts_key="ts", gap_s=30.0, min_len=5)
    obs = 0
    nul = np.zeros(n_null, dtype=float)
    n_codas = 0
    for b in bouts:
        t = np.array([r["ts"] for r in b], dtype=float)
        n_codas += len(t)
        t0 = float(t.min())
        span = float(t.max() - t0 + 1.0)
        obs += _count_label_free_near(t, 0.25)
        for k in range(n_null):
            q = t0 + (t - t0 + rng.uniform(-jitter_s, jitter_s, size=len(t))) % span
            nul[k] += _count_label_free_near(q, 0.25)
    nm = float(nul.mean())
    p_val = float((1 + np.sum(nul >= obs)) / (n_null + 1))
    return {
        "n_bouts": int(len(bouts)),
        "n_codas": int(n_codas),
        "jitter_half_width_s": jitter_s,
        "observed_pairs_le_0p25s": int(obs),
        "null_mean": round(nm, 2),
        "ratio": round(float(obs / max(nm, 1e-9)), 3),
        "p_one_sided": round(p_val, 4),
    }


def run_f04(
    s13_rows_ipi: list[dict[str, Any]],
    s05_rows: list[dict[str, Any]],
    seed: int = 20261225,
) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    primary_map, s13_prim = select_primary_tag_per_date(s13_rows_ipi)

    return {
        "finding": "f04_synchronous_onsets",
        "primary_tags_per_date": primary_map,
        "s13_labeled_pm2s": _s13_labeled_chorus(s13_prim, 2.0, rng),
        "s13_labeled_pm4s": _s13_labeled_chorus(s13_prim, 4.0, rng),
        "label_free_power_check_s13_pm2s": _label_free_chorus_test(s13_prim, lambda r: r["tag"], 2.0, rng),
        "label_free_s05_pm2s": _label_free_chorus_test(s05_rows, lambda r: r["rec"], 2.0, rng),
        "label_free_s05_pm4s": _label_free_chorus_test(s05_rows, lambda r: r["rec"], 4.0, rng),
    }
