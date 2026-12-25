"""Finding 5: Speaker mixing inflates apparent second-order sequence structure in S13.

Uses deduplicated S13 (single primary tag per date) with fixed dates.
Compares pooled mixed-speaker bouts vs streams split by annotated (REC, Whale) under
both hierarchical Dirichlet-backoff smoothing (tuned by LODO CV on training dates)
and Laplace smoothing (alpha = 0.5).

Includes:
- Sample-size subsampling and stream-length chunking controls.
- Honest coarseness controls: splitting every other coda (alt), random 2-way split,
  and permuted/circularly shifted speaker labels.
- Leave-one-date-out CV across all 14 dates in addition to the chronological split.
"""
from __future__ import annotations

import collections
import math
from typing import Any

import numpy as np

from .loaders import S13_SPLIT_DATE, select_primary_tag_per_date, split_bouts

K = 8


def _rhythm_feat(r: dict[str, Any]) -> np.ndarray | None:
    icis = r["icis"]
    if len(icis) < 2 or r["dur"] <= 0.0:
        return None
    tot = sum(icis)
    if tot <= 0.0:
        return None
    mu = tot / len(icis)
    var = sum((x - mu) ** 2 for x in icis) / len(icis)
    cv = math.sqrt(var) / mu
    return np.array([
        math.log(r["nc"]),
        math.log(r["dur"]),
        icis[0] / tot,
        icis[1] / tot,
        icis[-1] / tot,
        cv,
    ], dtype=float)


def _fit_kmeans(x: np.ndarray, k: int = K, seed: int = 42, iters: int = 40):
    mu = x.mean(axis=0)
    sd = x.std(axis=0) + 1e-9
    z = (x - mu) / sd
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(z), size=k, replace=False)
    cent = z[idx].copy()
    for _ in range(iters):
        d2 = ((z[:, None, :] - cent[None, :, :]) ** 2).sum(axis=2)
        lab = d2.argmin(axis=1)
        for j in range(k):
            m = lab == j
            if np.any(m):
                cent[j] = z[m].mean(axis=0)
    return mu, sd, cent


def _assign_kmeans(x: np.ndarray, mu: np.ndarray, sd: np.ndarray, cent: np.ndarray) -> np.ndarray:
    z = (x - mu) / sd
    d2 = ((z[:, None, :] - cent[None, :, :]) ** 2).sum(axis=2)
    return d2.argmin(axis=1)


def _counts(seqs: list[list[int]]):
    c0 = np.zeros(K, dtype=float)
    c1 = np.zeros((K, K), dtype=float)
    c2 = np.zeros((K, K, K), dtype=float)
    for s in seqs:
        for i, x in enumerate(s):
            c0[x] += 1.0
            if i >= 1:
                c1[s[i - 1], x] += 1.0
            if i >= 2:
                c2[s[i - 2], s[i - 1], x] += 1.0
    return c0, c1, c2


def _laplace(c0, c1, c2, alpha: float = 0.5):
    p1 = (c1 + alpha) / (c1.sum(axis=-1, keepdims=True) + alpha * K)
    p2 = (c2 + alpha) / (c2.sum(axis=-1, keepdims=True) + alpha * K)
    return p1, p2


def _dirichlet(c0, c1, c2, m1: float, m2: float):
    p0 = (c0 + 0.5) / (c0.sum() + 0.5 * K)
    p1 = (c1 + m1 * p0) / (c1.sum(axis=-1, keepdims=True) + m1)
    p2 = (c2 + m2 * p1[None, :, :]) / (c2.sum(axis=-1, keepdims=True) + m2)
    return p1, p2


def _eval_loss(p1: np.ndarray, p2: np.ndarray, seqs: list[list[int]]) -> tuple[float, float, int]:
    h1 = 0.0
    h2 = 0.0
    n = 0
    for s in seqs:
        for i in range(2, len(s)):
            a, b, x = s[i - 2], s[i - 1], s[i]
            h1 -= math.log2(max(float(p1[b, x]), 1e-12))
            h2 -= math.log2(max(float(p2[a, b, x]), 1e-12))
            n += 1
    return h1, h2, n


def _tune_dirichlet(date_to_seqs: dict[str, list[list[int]]]) -> tuple[float, float]:
    dates = sorted(date_to_seqs)
    if len(dates) < 2:
        return 8.0, 16.0
    grid = (2.0, 4.0, 8.0, 16.0, 32.0)
    best_m1 = 8.0
    best_h1 = float("inf")
    for m1 in grid:
        tot_h = 0.0
        tot_n = 0
        for d in dates:
            tr = [s for dd in dates if dd != d for s in date_to_seqs[dd]]
            va = date_to_seqs[d]
            p1, p2 = _dirichlet(*_counts(tr), m1, 16.0)
            h1, _h2, n = _eval_loss(p1, p2, va)
            tot_h += h1
            tot_n += n
        if tot_n > 0 and tot_h / tot_n < best_h1:
            best_h1 = tot_h / tot_n
            best_m1 = m1
    best_m2 = 16.0
    best_h2 = float("inf")
    for m2 in grid:
        tot_h = 0.0
        tot_n = 0
        for d in dates:
            tr = [s for dd in dates if dd != d for s in date_to_seqs[dd]]
            va = date_to_seqs[d]
            p1, p2 = _dirichlet(*_counts(tr), best_m1, m2)
            _h1, h2, n = _eval_loss(p1, p2, va)
            tot_h += h2
            tot_n += n
        if tot_n > 0 and tot_h / tot_n < best_h2:
            best_h2 = tot_h / tot_n
            best_m2 = m2
    return best_m1, best_m2


def _split_bouts_by_label(bouts: list[list[dict[str, Any]]], sym_key: str, lab_key: str) -> list[list[int]]:
    out = []
    for b in bouts:
        cur: dict[str, list[int]] = collections.defaultdict(list)
        for r in b:
            cur[str(r[lab_key])].append(int(r[sym_key]))
        for s in cur.values():
            if len(s) >= 3:
                out.append(s)
    return out


def _pooled_seqs(bouts: list[list[dict[str, Any]]], sym_key: str) -> list[list[int]]:
    return [[int(r[sym_key]) for r in b] for b in bouts if len(b) >= 3]


def _by_date_map(bouts: list[list[dict[str, Any]]], sym_key: str, lab_key: str | None) -> dict[str, list[list[int]]]:
    m: dict[str, list[list[int]]] = collections.defaultdict(list)
    for b in bouts:
        d = b[0]["date"]
        if lab_key is None:
            if len(b) >= 3:
                m[d].append([int(r[sym_key]) for r in b])
        else:
            cur: dict[str, list[int]] = collections.defaultdict(list)
            for r in b:
                cur[str(r[lab_key])].append(int(r[sym_key]))
            for s in cur.values():
                if len(s) >= 3:
                    m[d].append(s)
    return m


def _relabel_bouts(bouts: list[list[dict[str, Any]]], mode: str, rng: np.random.Generator):
    out = []
    for b in bouts:
        w = [r["whale"] for r in b]
        n = len(w)
        if mode == "perm":
            w2 = [w[i] for i in rng.permutation(n)]
        elif mode == "shift":
            k = int(rng.integers(1, n)) if n > 1 else 0
            w2 = w[k:] + w[:k]
        elif mode == "alt":
            w2 = [str(i % 2) for i in range(n)]
        elif mode == "rand2":
            w2 = [str(int(v)) for v in rng.integers(0, 2, size=n)]
        else:
            raise ValueError(mode)
        out.append([dict(r, relab=v) for r, v in zip(b, w2)])
    return out


def _eval_pair(
    tr_seqs: list[list[int]],
    ho_seqs: list[list[int]],
    use_dirichlet: bool,
    m1: float = 8.0,
    m2: float = 16.0,
) -> dict[str, Any]:
    c = _counts(tr_seqs)
    if use_dirichlet:
        p1, p2 = _dirichlet(*c, m1, m2)
    else:
        p1, p2 = _laplace(*c, alpha=0.5)
    h1, h2, n = _eval_loss(p1, p2, ho_seqs)
    if n == 0:
        return {"n": 0, "h1": None, "h2": None, "gain": None}
    return {
        "n": int(n),
        "h1": round(h1 / n, 5),
        "h2": round(h2 / n, 5),
        "gain": round((h1 - h2) / n, 5),
    }


def _date_boot_collapse(
    tr_p: list[list[int]],
    tr_s: list[list[int]],
    ho_p_by_d: dict[str, list[list[int]]],
    ho_s_by_d: dict[str, list[list[int]]],
    m_p: tuple[float, float],
    m_s: tuple[float, float],
    use_dir: bool,
    rng: np.random.Generator,
    n_boot: int = 2000,
) -> dict[str, Any]:
    dates = sorted(set(ho_p_by_d) & set(ho_s_by_d))
    pp = _dirichlet(*_counts(tr_p), *m_p) if use_dir else _laplace(*_counts(tr_p), 0.5)
    ps = _dirichlet(*_counts(tr_s), *m_s) if use_dir else _laplace(*_counts(tr_s), 0.5)
    ep = np.array([_eval_loss(*pp, ho_p_by_d[d]) for d in dates], dtype=float)
    es = np.array([_eval_loss(*ps, ho_s_by_d[d]) for d in dates], dtype=float)
    gp = float((ep[:, 0] - ep[:, 1]).sum() / ep[:, 2].sum())
    gs = float((es[:, 0] - es[:, 1]).sum() / es[:, 2].sum())
    col = float(1.0 - gs / gp) if abs(gp) > 1e-9 else 0.0

    k = len(dates)
    boots_col = np.empty(n_boot, dtype=float)
    boots_gs = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        idx = rng.integers(0, k, size=k)
        b_gp = float((ep[idx, 0] - ep[idx, 1]).sum() / max(ep[idx, 2].sum(), 1.0))
        b_gs = float((es[idx, 0] - es[idx, 1]).sum() / max(es[idx, 2].sum(), 1.0))
        boots_gs[i] = b_gs
        boots_col[i] = 1.0 - b_gs / b_gp if abs(b_gp) > 1e-9 else 0.0
    return {
        "n_test_dates": int(k),
        "pooled_n": int(ep[:, 2].sum()),
        "single_n": int(es[:, 2].sum()),
        "pooled_h1": round(float(ep[:, 0].sum() / ep[:, 2].sum()), 5),
        "pooled_h2": round(float(ep[:, 1].sum() / ep[:, 2].sum()), 5),
        "pooled_gain": round(gp, 5),
        "single_h1": round(float(es[:, 0].sum() / es[:, 2].sum()), 5),
        "single_h2": round(float(es[:, 1].sum() / es[:, 2].sum()), 5),
        "single_gain": round(gs, 5),
        "single_gain_ci95": [round(float(x), 5) for x in np.percentile(boots_gs, [2.5, 97.5])],
        "collapse_pct": round(100.0 * col, 2),
        "collapse_pct_ci95": [round(float(100.0 * x), 2) for x in np.percentile(boots_col, [2.5, 97.5])],
    }


def _chunk_to_lengths(seqs: list[list[int]], target_lens: list[int], rng: np.random.Generator) -> list[list[int]]:
    pool = [list(s) for s in seqs]
    out = []
    for L in rng.permutation(target_lens):
        cands = [i for i, s in enumerate(pool) if len(s) >= int(L)]
        if not cands:
            continue
        i = cands[int(rng.integers(len(cands)))]
        out.append(pool[i][:int(L)])
        pool[i] = pool[i][int(L):]
    return out


def run_f05(s13_rows_ipi: list[dict[str, Any]], seed: int = 20261225) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    primary_map, s13_prim = select_primary_tag_per_date(s13_rows_ipi)

    # Filter rows with valid rhythm features and whale labels
    valid = []
    for r in s13_prim:
        ft = _rhythm_feat(r)
        if ft is None or not r["whale"]:
            continue
        item = dict(r)
        item["feat"] = ft
        valid.append(item)

    dev_rows = [r for r in valid if r["date"] <= S13_SPLIT_DATE]
    # Fit alphabets strictly on earlier dates
    cnt = collections.Counter(r["guy_type"] for r in dev_rows if r["guy_type"])
    top7 = [k for k, _ in sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[:7]]
    ct_map = {name: i for i, name in enumerate(top7)}
    feats_dev = np.vstack([r["feat"] for r in dev_rows])
    mu, sd, cent = _fit_kmeans(feats_dev, k=K, seed=42, iters=40)
    all_km = _assign_kmeans(np.vstack([r["feat"] for r in valid]), mu, sd, cent)
    for r, km in zip(valid, all_km):
        r["ct8"] = ct_map.get(r["guy_type"], 7)
        r["km8"] = int(km)

    bouts_all = split_bouts(valid, key_fn=lambda r: r["tag"], ts_key="ts", gap_s=30.0, min_len=3)
    dev_bouts = [b for b in bouts_all if b[0]["date"] <= S13_SPLIT_DATE]
    ho_bouts = [b for b in bouts_all if b[0]["date"] > S13_SPLIT_DATE]

    results: dict[str, Any] = {
        "finding": "f05_speaker_mixing_illusion",
        "primary_tags_per_date": primary_map,
        "alphabets": {},
    }

    for sym in ("ct8", "km8"):
        tr_p = _pooled_seqs(dev_bouts, sym)
        tr_s = _split_bouts_by_label(dev_bouts, sym, "whale")
        ho_p_d = _by_date_map(ho_bouts, sym, None)
        ho_s_d = _by_date_map(ho_bouts, sym, "whale")
        ho_p = [s for v in ho_p_d.values() for s in v]
        ho_s = [s for v in ho_s_d.values() for s in v]

        m_p = _tune_dirichlet(_by_date_map(dev_bouts, sym, None))
        m_s = _tune_dirichlet(_by_date_map(dev_bouts, sym, "whale"))

        dir_res = _date_boot_collapse(tr_p, tr_s, ho_p_d, ho_s_d, m_p, m_s, True, rng)
        dir_res["tuned_smoothing"] = {"pooled": list(m_p), "single": list(m_s)}
        lap_res = _date_boot_collapse(tr_p, tr_s, ho_p_d, ho_s_d, (0.0, 0.0), (0.0, 0.0), False, rng)

        # Length-matched chunking control (200 draws, Dirichlet)
        target_tr_lens = [len(s) for s in tr_s]
        target_ho_lens = [len(s) for s in ho_s]
        chunk_gains = []
        for _ in range(200):
            ctr = _chunk_to_lengths(tr_p, target_tr_lens, rng)
            cho = _chunk_to_lengths(ho_p, target_ho_lens, rng)
            g = _eval_pair(ctr, cho, True, *m_p)["gain"]
            if g is not None:
                chunk_gains.append(g)

        # Training sample-size subsampling control matching single-whale training events
        n_single_tr = sum(max(0, len(s) - 2) for s in tr_s)
        sub_gains = []
        for _ in range(200):
            idx = rng.permutation(len(tr_p))
            sub = []
            acc = 0
            for i in idx:
                sub.append(tr_p[i])
                acc += max(0, len(tr_p[i]) - 2)
                if acc >= n_single_tr:
                    break
            g = _eval_pair(sub, ho_p, True, *m_p)["gain"]
            if g is not None:
                sub_gains.append(g)

        # Honest coarseness controls: alt (every other coda), rand2, perm, shift
        gp_dir = dir_res["pooled_gain"]
        controls = {}
        for mode, n_rep in (("alt", 1), ("rand2", 200), ("perm", 200), ("shift", 200)):
            gs = []
            for _ in range(n_rep):
                db = _relabel_bouts(dev_bouts, mode, rng)
                hb = _relabel_bouts(ho_bouts, mode, rng)
                rtr = _split_bouts_by_label(db, sym, "relab")
                rho = _split_bouts_by_label(hb, sym, "relab")
                g = _eval_pair(rtr, rho, True, *m_s)["gain"]
                if g is not None:
                    gs.append(g)
            ga = np.array(gs, dtype=float)
            cols = 100.0 * (1.0 - ga / gp_dir)
            controls[mode] = {
                "n_reps": int(n_rep),
                "mean_gain": round(float(ga.mean()), 5),
                "mean_collapse_pct": round(float(cols.mean()), 2),
                "collapse_pct_ci95": [round(float(x), 2) for x in np.percentile(cols, [2.5, 97.5])],
            }

        # Leave-one-date-out CV across ALL 14 dates
        all_dates = sorted({b[0]["date"] for b in bouts_all})
        lodo_ep, lodo_es = [], []
        for d in all_dates:
            tr_b = [b for b in bouts_all if b[0]["date"] != d]
            va_b = [b for b in bouts_all if b[0]["date"] == d]
            pp = _dirichlet(*_counts(_pooled_seqs(tr_b, sym)), *m_p)
            ps = _dirichlet(*_counts(_split_bouts_by_label(tr_b, sym, "whale")), *m_s)
            lodo_ep.append(_eval_loss(*pp, _pooled_seqs(va_b, sym)))
            lodo_es.append(_eval_loss(*ps, _split_bouts_by_label(va_b, sym, "whale")))
        ep_a = np.array(lodo_ep, dtype=float)
        es_a = np.array(lodo_es, dtype=float)
        lgp = float((ep_a[:, 0] - ep_a[:, 1]).sum() / ep_a[:, 2].sum())
        lgs = float((es_a[:, 0] - es_a[:, 1]).sum() / es_a[:, 2].sum())
        lodo_col = 100.0 * (1.0 - lgs / lgp)

        results["alphabets"][sym] = {
            "dirichlet_chronological": dir_res,
            "laplace_chronological": lap_res,
            "chunk_length_control": {
                "mean_gain": round(float(np.mean(chunk_gains)), 5),
                "ci95": [round(float(x), 5) for x in np.percentile(chunk_gains, [2.5, 97.5])],
            },
            "train_subsample_control": {
                "target_train_events": int(n_single_tr),
                "mean_gain": round(float(np.mean(sub_gains)), 5),
                "ci95": [round(float(x), 5) for x in np.percentile(sub_gains, [2.5, 97.5])],
            },
            "coarseness_controls": controls,
            "lodo_all_14_dates": {
                "pooled_gain": round(lgp, 5),
                "single_gain": round(lgs, 5),
                "collapse_pct": round(lodo_col, 2),
                "pooled_n": int(ep_a[:, 2].sum()),
                "single_n": int(es_a[:, 2].sum()),
            },
        }
    return results
