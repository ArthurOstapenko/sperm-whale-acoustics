"""Finding 8: Public Sperm Whale Dataset Quality Audit.

Re-verifies eight concrete defects found in public datasets:
1. DominicaCodas.csv (S01): mixed dd/mm/yyyy and dd-mm-yyyy date formats and pre-2011 sorting.
2. Cross-file physical coda overlap across S01, SWD, and S13, plus SWD alphabetical REC split.
3. S05 SegmentWhale is reproducible from timestamps alone as a lowest-free-overlap-slot counter.
4. S13 dual-tag speaker audit (inter-tag agreement, kappa, non-focal buckets split, double Focal=1,
   sw119a/b duplicates, sw100a/b clock drift).
5. S07 WhAM clips: 48 kHz stereo mismatch against S01 and 120 kHz single-tag origin (sw061b).
6. S03 Galapagos vowel table: vowel label 'a' coincides with missing mean_pk2.
7. S02 Pacific codas: 5 ms / 12.5 ms quantization grids and REG low within_clan_correlation days.
8. WhaleSonic HDF5 calibration emissions (2023-12-28 and 2024-01-12): Lubell LL916 test tones
   mimic narrowband slow clicks with high DAC waveform correlation.
"""
from __future__ import annotations

import bisect
import collections
import csv
import json
import math
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np

from .loaders import S02_CUTOFFS, S13_SPLIT_DATE, parse_s13_date, safe_float

DUAL_PAIRS = [
    ("sw119a", "sw119b", -1870.0),
    ("sw078a", "sw078c", -2467.0),
    ("sw078b", "sw078c", -1242.5),
    ("sw090a", "sw090b", -1449.5),
    ("sw091a", "sw091b", -2000.0),
    ("sw100a", "sw100b", -10088.5),
    ("sw133a", "sw133b", -109.0),
]


def _same_clicks(a: dict[str, Any], b: dict[str, Any], tol: float = 0.005) -> bool:
    if a["nc"] != b["nc"]:
        return False
    n = a["nc"] - 1
    return max(abs(x - y) for x, y in zip(a["icis_padded"][:n], b["icis_padded"][:n])) < tol


def _hms_to_sec(s: str) -> float | None:
    try:
        h, m, sec = map(float, s.strip().split(":"))
        return h * 3600.0 + m * 60.0 + sec
    except Exception:
        return None


def _audit_s01(s01_rows: list[dict[str, Any]], s01_stats: dict[str, int], s13_rows: list[dict[str, Any]]) -> dict[str, Any]:
    s13_cnums = {r["coda_num"]: r["date"] for r in s13_rows}
    ec1_2011 = [r for r in s01_rows if r["clan"] == "EC1" and r["year"] >= 2011]
    ec1_slash = [r for r in ec1_2011 if "/" in r["raw_date"]]
    ec1_slash_in_s13_dev = sum(1 for r in ec1_slash if s13_cnums.get(r["coda_num"], "9") <= S13_SPLIT_DATE)

    # Pre-2011 sorting check (2010 single-whale runs)
    q = sorted((r for r in s01_rows if 2010 <= r["year"] <= 2012), key=lambda r: (r["date"], r["coda_num_int"]))
    runs = []
    if q:
        cur = [q[0]]
        for r in q[1:]:
            if (r["date"], r["idn"]) == (cur[-1]["date"], cur[-1]["idn"]):
                cur.append(r)
            else:
                if cur[0]["idn"] not in ("", "0") and len(cur) >= 5:
                    runs.append(cur)
                cur = [r]
        if cur[0]["idn"] not in ("", "0") and len(cur) >= 5:
            runs.append(cur)
    steps = [b["nc"] - a["nc"] for run in runs for a, b in zip(run, run[1:])]
    return {
        "total_rows": s01_stats["total_rows"],
        "slash_date_rows": s01_stats["slash_dates"],
        "hyphen_date_rows": s01_stats["hyphen_dates"],
        "hyphen_pct": round(100.0 * s01_stats["hyphen_dates"] / max(s01_stats["total_rows"], 1), 2),
        "bad_date_rows": s01_stats["bad_dates"],
        "ec1_post_2011_total": len(ec1_2011),
        "ec1_post_2011_kept_by_slash_parser": len(ec1_slash),
        "ec1_post_2011_slash_in_s13_earlier": ec1_slash_in_s13_dev,
        "pre_2011_runs_codas": sum(len(r) for r in runs),
        "pre_2011_runs_years": sorted({r["year"] for run in runs for r in run}),
        "pre_2011_click_steps_up": sum(1 for x in steps if x > 0),
        "pre_2011_click_steps_down": sum(1 for x in steps if x < 0),
    }


def _audit_overlap_and_swd(
    s01_rows: list[dict[str, Any]],
    swd_rows: list[dict[str, Any]],
    s13_rows: list[dict[str, Any]],
) -> dict[str, Any]:
    idx: dict[tuple[str, int], list[dict[str, Any]]] = collections.defaultdict(list)
    for q in swd_rows:
        if q["ts"] is not None and q["icis"]:
            idx[(q["tag"], q["nc"])].append(q)

    in_swd = 0
    same_whale = 0
    for r in s13_rows:
        hit = None
        if r["icis"]:
            for q in idx.get((r["tag"], r["nc"]), []):
                if abs(q["ts"] - r["ts"]) <= 0.02 and abs(q["icis"][0] - r["icis"][0]) < 0.002:
                    hit = q
                    break
        if hit is not None:
            in_swd += 1
            if hit["whale"] == r["whale"]:
                same_whale += 1

    s13_cnums = {r["coda_num"] for r in s13_rows}
    s01_2014 = [r for r in s01_rows if r["year"] >= 2014]
    s01_2014_in_s13 = sum(1 for r in s01_2014 if r["coda_num"] in s13_cnums)
    s01_all_in_s13 = sum(1 for r in s01_rows if r["coda_num"] in s13_cnums)

    tag_date = {r["tag"]: r["date"] for r in s13_rows}
    swd_late = [r for r in swd_rows if r["rec"] >= "sw090b004_27750"]
    swd_late_early = [r for r in swd_late if tag_date.get(r["tag"], "9") <= S13_SPLIT_DATE]
    swd_late_2014 = [r for r in swd_late_early if tag_date[r["tag"]].startswith("2014")]

    return {
        "s13_total_rows": len(s13_rows),
        "s13_in_swd": in_swd,
        "s13_in_swd_pct": round(100.0 * in_swd / max(len(s13_rows), 1), 2),
        "s13_swd_same_whale": same_whale,
        "s01_all_in_s13": s01_all_in_s13,
        "s01_2014_onward_total": len(s01_2014),
        "s01_2014_onward_in_s13": s01_2014_in_s13,
        "s01_2014_onward_pct": round(100.0 * s01_2014_in_s13 / max(len(s01_2014), 1), 2),
        "swd_alpha_late_split_total": len(swd_late),
        "swd_alpha_late_from_earlier_dates": len(swd_late_early),
        "swd_alpha_late_earlier_pct": round(100.0 * len(swd_late_early) / max(len(swd_late), 1), 2),
        "swd_alpha_late_from_2014": len(swd_late_2014),
    }


def _audit_s05(s05_rows: list[dict[str, Any]]) -> dict[str, Any]:
    by_rec: dict[str, list[tuple[float, float, str]]] = collections.defaultdict(list)
    for r in s05_rows:
        by_rec[r["rec"]].append((r["ts"], r["end"], r["seg_whale"]))
    rebuilt = tot = n2 = n2_ov1 = 0
    for rec, items in by_rec.items():
        items.sort(key=lambda x: x[0])
        active: list[tuple[float, str]] = []
        for t, e, w in items:
            active = [(ee, ww) for ee, ww in active if ee > t]
            used = {ww for _, ww in active}
            slot = 1
            while str(slot) in used:
                slot += 1
            rebuilt += int(str(slot) == w)
            tot += 1
            if w == "2":
                n2 += 1
                n2_ov1 += int(any(ww == "1" for _, ww in active))
            active.append((e, w))
    return {
        "total_codas": tot,
        "slot_reproduced": rebuilt,
        "slot_reproduced_pct": round(100.0 * rebuilt / max(tot, 1), 2),
        "seg2_total": n2,
        "seg2_overlapping_seg1": n2_ov1,
        "seg2_overlap_pct": round(100.0 * n2_ov1 / max(n2, 1), 2),
    }


def _audit_s13_dual_tag(s13_rows_ipi: list[dict[str, Any]]) -> dict[str, Any]:
    by_tag: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for r in s13_rows_ipi:
        by_tag[r["tag"]].append(r)

    align_table = []
    for ta, tb, off in DUAL_PAIRS:
        if ta not in by_tag or tb not in by_tag:
            continue
        matches = [
            (a, b) for a in by_tag[ta] for b in by_tag[tb]
            if a["nc"] == b["nc"] and abs(a["dur"] - b["dur"]) < 0.03
            and a["ipi_med"] is not None and b["ipi_med"] is not None
            and abs(a["ipi_med"] - b["ipi_med"]) < 0.15
            and abs(b["ts"] - a["ts"] - off) < 1.5
        ]
        if len(matches) < 2:
            continue
        x = np.array([a["ts"] for a, _ in matches], dtype=float)
        y = np.array([b["ts"] for _, b in matches], dtype=float)
        slope, intercept = np.polyfit(x, y, 1)
        res_sd_ms = float(1000.0 * np.std(y - slope * x - intercept))
        dici = [
            1000.0 * max(abs(p - q) for p, q in zip(a["icis_padded"][:a["nc"] - 1], b["icis_padded"][:a["nc"] - 1]))
            for a, b in matches
        ]
        ta_on = _hms_to_sec(by_tag[ta][0]["tag_on"])
        tb_on = _hms_to_sec(by_tag[tb][0]["tag_on"])
        align_table.append({
            "pair": f"{ta}/{tb}",
            "n_matched": len(matches),
            "offset_used_s": off,
            "tag_on_predicted_offset_s": round(ta_on - tb_on, 1) if (ta_on is not None and tb_on is not None) else None,
            "drift_ppm": round(1e6 * (slope - 1.0), 1),
            "residual_sd_ms": round(res_sd_ms, 1),
            "median_max_dici_ms": round(float(np.median(dici)), 2),
        })

    # Reliability on four clean pairs
    clean_pairs = [
        ("sw119a", "sw119b", -1870.0),
        ("sw078a", "sw078c", -2467.0),
        ("sw090a", "sw090b", -1449.5),
        ("sw091a", "sw091b", -2000.0),
    ]
    mat = np.zeros((2, 2), dtype=int)
    foc_both = foc_any = 0
    nf_split = nf_total = 0
    for ta, tb, off in clean_pairs:
        m = [(a, b) for a in by_tag[ta] for b in by_tag[tb] if _same_clicks(a, b) and abs(b["ts"] - a["ts"] - off) < 1.5]
        s, ic = np.polyfit([a["ts"] for a, _ in m], [b["ts"] for _, b in m], 1)
        m = sorted(((a, b) for a, b in m if abs(b["ts"] - s * a["ts"] - ic) < 0.1), key=lambda p: p[0]["ts"])
        for (a, b), (c, d) in zip(m, m[1:]):
            if c["ts"] - a["ts"] <= 30.0:
                mat[int(a["whale"] == c["whale"]), int(b["whale"] == d["whale"])] += 1
        foc_both += sum(1 for a, b in m if a["focal"] == "1.0" and b["focal"] == "1.0")
        foc_any += sum(1 for a, b in m if a["focal"] == "1.0" or b["focal"] == "1.0")
        for x_i, y_i in ((0, 1), (1, 0)):
            last = {}
            for p in m:
                u, v = p[x_i], p[y_i]
                q = last.get(u["whale"])
                if q and u["ts"] - q[0]["ts"] <= 30.0 and u["focal"] == "0.0" and q[0]["focal"] == "0.0":
                    nf_total += 1
                    nf_split += int(v["whale"] != q[1]["whale"])
                last[u["whale"]] = p

    n_pairs = int(mat.sum())
    po = float(np.trace(mat) / n_pairs)
    pe = float(sum(mat[k].sum() * mat[:, k].sum() for k in (0, 1)) / (n_pairs ** 2))
    kappa = (po - pe) / (1.0 - pe)

    # sw119a/b exact duplicate count
    sw119_dups = 0
    if "sw119a" in by_tag and "sw119b" in by_tag:
        sw119_dups = sum(
            1 for a in by_tag["sw119a"]
            if any(_same_clicks(a, b) and abs(b["ts"] - a["ts"] + 1870.0) < 1.5 for b in by_tag["sw119b"])
        )

    return {
        "alignment_table": align_table,
        "inter_tag_pairs": n_pairs,
        "inter_tag_agreement_pct": round(100.0 * po, 2),
        "cohens_kappa": round(kappa, 3),
        "dual_focal_both": foc_both,
        "dual_focal_any": foc_any,
        "dual_focal_both_pct": round(100.0 * foc_both / max(foc_any, 1), 2),
        "nonfocal_buckets_split": nf_split,
        "nonfocal_buckets_total": nf_total,
        "nonfocal_split_pct": round(100.0 * nf_split / max(nf_total, 1), 2),
        "sw119_shared_codas": sw119_dups,
    }


def _audit_s03(s03_rows: list[dict[str, Any]]) -> dict[str, Any]:
    ct: dict[str, dict[str, int]] = collections.defaultdict(lambda: {"missing_pk2": 0, "present_pk2": 0})
    for r in s03_rows:
        lbl = r["autovbycoda"] or "BLANK"
        if r["mean_pk2"] is None:
            ct[lbl]["missing_pk2"] += 1
        else:
            ct[lbl]["present_pk2"] += 1
    return {
        "total_rows": len(s03_rows),
        "vowel_vs_mean_pk2": {k: v for k, v in sorted(ct.items())},
    }


def _audit_s02(s02_rows: list[dict[str, Any]]) -> dict[str, Any]:
    q3 = [r for r in s02_rows if r["clan"] in S02_CUTOFFS and len(r["icis"]) >= 3]
    by_clan = {}
    for cl in sorted(S02_CUTOFFS):
        sub = [r for r in q3 if r["clan"] == cl]
        by_clan[cl] = {
            "n": len(sub),
            "pct_5ms": round(100.0 * sum(r["is_5ms"] for r in sub) / max(len(sub), 1), 2),
            "pct_12p5ms": round(100.0 * sum(r["is_12p5ms"] for r in sub) / max(len(sub), 1), 2),
        }
    by_ly: dict[tuple[str, int], list[dict[str, Any]]] = collections.defaultdict(list)
    for r in q3:
        by_ly[(r["loc"], r["year"])].append(r)
    coarse_ly = []
    for (loc, yr), sub in sorted(by_ly.items(), key=lambda x: (x[0][1], x[0][0])):
        p5 = sum(r["is_5ms"] for r in sub) / len(sub)
        p12 = sum(r["is_12p5ms"] for r in sub) / len(sub)
        if max(p5, p12) > 0.30 and len(sub) >= 10:
            coarse_ly.append({
                "loc": loc,
                "year": yr,
                "n": len(sub),
                "pct_5ms": round(100.0 * p5, 1),
                "pct_12p5ms": round(100.0 * p12, 1),
            })

    reg_late = [r for r in s02_rows if r["clan"] == "REG" and r["date"] and r["date"] >= S02_CUTOFFS["REG"]]
    reg_low = [r for r in reg_late if r["within_clan_corr"] is not None and r["within_clan_corr"] < 0.2]
    reg_low_days = collections.Counter((r["loc"], r["date"], round(r["within_clan_corr"], 4)) for r in reg_low)
    return {
        "grid_by_clan": by_clan,
        "coarse_loc_years": coarse_ly,
        "reg_late_total": len(reg_late),
        "reg_late_low_wcc_lt_0p2": len(reg_low),
        "reg_late_low_wcc_pct": round(100.0 * len(reg_low) / max(len(reg_late), 1), 2),
        "reg_low_wcc_days": [
            {"loc": loc, "date": dt, "within_clan_corr": wcc, "n": n}
            for (loc, dt, wcc), n in sorted(reg_low_days.items())
        ],
    }


def run_f08_csv_part(
    s01_rows: list[dict[str, Any]],
    s01_stats: dict[str, int],
    swd_rows: list[dict[str, Any]],
    s13_rows: list[dict[str, Any]],
    s13_rows_ipi: list[dict[str, Any]],
    s02_rows: list[dict[str, Any]],
    s03_rows: list[dict[str, Any]],
    s05_rows: list[dict[str, Any]],
) -> dict[str, Any]:
    return {
        "finding": "f08_dataset_quality_audit",
        "s01_dominica": _audit_s01(s01_rows, s01_stats, s13_rows),
        "caribbean_overlap_and_swd_split": _audit_overlap_and_swd(s01_rows, swd_rows, s13_rows),
        "s05_segment_whale_slots": _audit_s05(s05_rows),
        "s13_dual_tag": _audit_s13_dual_tag(s13_rows_ipi),
        "s03_vowel_pk2": _audit_s03(s03_rows),
        "s02_grid_and_reg_wcc": _audit_s02(s02_rows),
    }


def run_f08_s07_audit(
    s01_path: Path,
    s13_path: Path,
    s07_raw_clicks_path: Path,
    coda_table_path: Path,
) -> dict[str, Any]:
    """Audit S07 48 kHz stereo mismatch against S01 and 120 kHz single-tag sw061b origin."""
    clips = sorted(json.loads(s07_raw_clicks_path.read_text(encoding="utf-8"))["clips"], key=lambda c: c["clip_id"])
    with s01_path.open(encoding="utf-8-sig", newline="") as f:
        s01 = list(csv.DictReader(f))
    dur = np.array([float(r["Duration"]) for r in s01], dtype=float)
    order = np.argsort(dur)
    ds = dur[order]
    tails: list[int] = []
    tail_node: list[int] = []
    nodes: list[tuple[int, int, int]] = []
    for i, c in enumerate(clips):
        lo, hi = np.searchsorted(ds, [c["dur_s"] - 1.002, c["dur_s"] - 0.998])
        for r in sorted(order[lo:hi], reverse=True):
            k = bisect.bisect_left(tails, r)
            nodes.append((i, int(r), tail_node[k - 1] if k else -1))
            if k == len(tails):
                tails.append(int(r))
                tail_node.append(len(nodes) - 1)
            else:
                tails[k], tail_node[k] = int(r), len(nodes) - 1
    m: dict[int, int] = {}
    node_i = tail_node[-1]
    while node_i >= 0:
        ci, ri, node_i = nodes[node_i]
        m[ci] = ri
    runs = {i for i in m if any(j in m and m[j] - m[i] == clips[j]["clip_id"] - clips[i]["clip_id"] for j in (i - 1, i + 1))}

    rng = np.random.default_rng(1)
    by_stratum: dict[str, list[int]] = collections.defaultdict(lambda: [0, 0])
    ctrl_ok = ctrl_n = 0

    def pattern_found(clip, row) -> bool | None:
        t = np.array([c["t_s"] for c in clip["clicks"]], dtype=float)
        icis = [x for x in (safe_float(row.get(f"ICI{k}")) or 0.0 for k in range(1, 10)) if x > 0]
        if len(t) == 0 or len(icis) < 2:
            return None
        want = np.concatenate([[0.0], np.cumsum(icis)])
        return max(int(np.sum(np.min(np.abs(t0 + want[:, None] - t[None, :]), axis=1) < 0.004)) for t0 in t) / len(want) >= 0.8

    for i in runs:
        fnd = pattern_found(clips[i], s01[m[i]])
        if fnd is None:
            continue
        key = f"{clips[i]['n_ch']}ch_{int(clips[i]['fs'])}Hz"
        by_stratum[key][0] += int(fnd)
        by_stratum[key][1] += 1
        g = pattern_found(clips[i], s01[int(rng.integers(len(s01)))])
        if g is not None:
            ctrl_ok += int(g)
            ctrl_n += 1

    # 120 kHz single-tag origin check
    clicks_120 = json.loads(coda_table_path.read_text(encoding="utf-8"))["h120_clicks"]
    s13_cum = []
    with s13_path.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            nf = safe_float(r.get("nClicks"))
            if nf is None:
                continue
            n = int(round(nf))
            ic = [safe_float(r.get(f"ICI{k}")) for k in range(1, min(40, n - 1) + 1)]
            if n >= 4 and len(ic) == n - 1 and all(v is not None and v > 0 for v in ic):
                s13_cum.append((r["Tag"].strip(), np.concatenate([[0.0], np.cumsum([float(v) for v in ic])])))
    by_clip: dict[int, list[float]] = collections.defaultdict(list)
    for c in clicks_120:
        by_clip[int(c["clip_id"])].append(float(c["t_s"]))

    def best_err(t: np.ndarray) -> tuple[float, str | None]:
        best = (9.0, None)
        for tag, cum in s13_cum:
            for t0 in t:
                want = t0 + cum
                j = np.clip(np.searchsorted(t, want), 1, len(t) - 1)
                e = float(np.max(np.minimum(np.abs(t[j] - want), np.abs(t[j - 1] - want))))
                if e < best[0]:
                    best = (e, tag)
        return best

    rng2 = np.random.default_rng(0)
    tag_hits: collections.Counter[str] = collections.Counter()
    errs_ms = []
    usable = jit_hits = 0
    for ts in by_clip.values():
        t = np.array(sorted(ts), dtype=float)
        if len(t) < 4:
            continue
        usable += 1
        e, tag = best_err(t)
        if e <= 0.0015 and tag is not None:
            tag_hits[tag] += 1
            errs_ms.append(e * 1000.0)
        je, _ = best_err(np.sort(t + rng2.normal(0.0, 0.004, len(t))))
        jit_hits += int(je <= 0.0015)

    return {
        "n_clips_total": len(clips),
        "n_matched_in_order": len(m),
        "n_consecutive_runs": len(runs),
        "pattern_match_by_stratum": {
            k: {"matched": v[0], "total": v[1], "pct": round(100.0 * v[0] / max(v[1], 1), 1)}
            for k, v in sorted(by_stratum.items())
        },
        "random_row_control": {"matched": ctrl_ok, "total": ctrl_n, "pct": round(100.0 * ctrl_ok / max(ctrl_n, 1), 1)},
        "h120_usable_clips": usable,
        "h120_matched_tags": dict(tag_hits),
        "h120_median_worst_err_ms": round(float(np.median(errs_ms)), 3) if errs_ms else None,
        "h120_jitter_control_hits": jit_hits,
    }


def run_f08_whalesonic_audit(
    h5_paths: dict[str, Path],
    c62_summary_path: Path | None = None,
) -> dict[str, Any]:
    """Verify logged Lubell LL916 loudspeaker /emissions correlate up to ~0.97 with recorded audio."""
    import h5py
    from scipy.signal import butter, fftconvolve, sosfiltfilt

    fs = 100000.0
    c_sound = 1474.4
    sos = np.vstack([
        butter(4, 500.0, btype="highpass", fs=fs, output="sos"),
        butter(4, 25000.0, btype="lowpass", fs=fs, output="sos"),
    ])
    buoys = ("Rec-A", "Rec-B", "Rec-C", "Rec-D")

    def parse_ts(s: str) -> float:
        return datetime.fromisoformat(s[:26]).timestamp()

    ev_by_tag: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    if c62_summary_path is not None and c62_summary_path.exists():
        summ = json.loads(c62_summary_path.read_text(encoding="utf-8"))
        for e in summ.get("holdout_events", []):
            ev_by_tag[e["rec"]].append(e)

    out_recs = {}
    max_ncc_all = 0.0
    total_matched = 0
    for tag, h5p in sorted(h5_paths.items()):
        with h5py.File(str(h5p), "r") as h:
            t0 = parse_ts(str(h.attrs["start_time"]))
            emissions = []
            if "emissions" in h:
                for k in sorted(h["emissions"]):
                    g = h["emissions"][k]
                    emissions.append({
                        "key": k,
                        "t": parse_ts(str(g.attrs["time"])) - t0,
                        "p": np.array([float(g.attrs[a]) for a in "xyz"], dtype=float),
                    })
            tr = {}
            for b in buoys:
                q = h[f"recorders/{b}/track"]
                tt = np.array([parse_ts(x.decode() if isinstance(x, bytes) else str(x)) for x in q["time"][:]], dtype=float) - t0
                tr[b] = (tt, np.column_stack([q["x"][:], q["y"][:], q["z"][:]]))

            def pos(b: str, t: float) -> np.ndarray:
                return np.array([np.interp(t, tr[b][0], tr[b][1][:, j]) for j in range(3)], dtype=float)

            # Check both (a) raw emission pulses directly from /emissions and (b) C62-logged event times
            nccs = []
            lags_ms = []
            direct_nccs = []
            # Direct emission verification on first 5 emissions (at u=0.0..2.0 s closing/opening 1 kHz tone)
            for em in emissions[:5]:
                spk_raw = np.asarray(h[f"emissions/{em['key']}/channels/speaker"][:], dtype=float)
                spk_f = sosfiltfilt(sos, spk_raw)
                d0 = float(np.linalg.norm(pos("Rec-A", em["t"]) - em["p"]))
                arr_idx = int((em["t"] + d0 / c_sound) * fs)
                ch = h["recorders/Rec-A/channels/Tetra-Top"]
                # Match a 60 ms slice at the opening 1 kHz pulse peak inside spk_f[:2*fs]
                win_len = 6000
                s_open = spk_f[:int(3.0 * fs)]
                pk = int(np.argmax(np.abs(s_open)))
                a_s = max(0, pk - win_len // 2)
                b_s = min(len(spk_f), a_s + win_len)
                tmpl = spk_f[a_s:b_s]
                tmpl = tmpl - tmpl.mean()
                r0 = max(0, arr_idx + a_s - int(0.15 * fs))
                r1 = min(len(ch), arr_idx + b_s + int(0.15 * fs))
                if r1 - r0 > len(tmpl) + 1000:
                    rec_seg = sosfiltfilt(sos, np.asarray(ch[r0:r1], dtype=float))
                    cc = fftconvolve(rec_seg, tmpl[::-1], "valid")
                    c1 = np.concatenate([[0.0], np.cumsum(rec_seg)])
                    c2 = np.concatenate([[0.0], np.cumsum(rec_seg * rec_seg)])
                    n = len(tmpl)
                    var = np.maximum((c2[n:] - c2[:-n]) - (c1[n:] - c1[:-n]) ** 2 / n, 1e-30)
                    ncc = np.abs(cc) / np.sqrt(var * float(np.sum(tmpl * tmpl)))
                    direct_nccs.append(float(np.max(ncc)))

            # Match against C62 holdout events if available
            n_ev_inside = 0
            n_ev_gong_inside = 0
            spk_cache: dict[str, np.ndarray] = {}
            for e in ev_by_tag.get(tag, []):
                is_gong = e["med_lh"] >= 8 and e["med_sfm"] <= -13 and e["med_d90"] >= 14 and e["med_fpk"] < 3.8
                for em in emissions:
                    d_arr = np.array([np.linalg.norm(pos(b, e["t"]) - em["p"]) for b in buoys], dtype=float)
                    u = e["t"] - d_arr[0] / c_sound - em["t"]
                    if -0.05 <= u <= 21.05:
                        n_ev_inside += 1
                        n_ev_gong_inside += int(is_gong)
                        if em["key"] not in spk_cache:
                            spk_cache[em["key"]] = sosfiltfilt(sos, np.asarray(h[f"emissions/{em['key']}/channels/speaker"][:], dtype=float))
                        s = spk_cache[em["key"]]
                        i = int(e["t"] * fs)
                        ch = h["recorders/Rec-A/channels/Tetra-Top"]
                        if i - 13000 < 0 or i + 13000 > len(ch):
                            break
                        x = sosfiltfilt(sos, np.asarray(ch[i - 13000:i + 13000], dtype=float))[10000:16000]
                        x = x - x.mean()
                        a0 = max(0, int((u - 0.25) * fs))
                        b0 = min(len(s), int((u + 0.25) * fs))
                        w = s[a0:b0]
                        if len(w) > 6000:
                            cc = fftconvolve(w, x[::-1], "valid")
                            c1 = np.concatenate([[0.0], np.cumsum(w)])
                            c2 = np.concatenate([[0.0], np.cumsum(w * w)])
                            n = 6000
                            var = np.maximum((c2[n:] - c2[:-n]) - (c1[n:] - c1[:-n]) ** 2 / n, 1e-30)
                            ncc = np.abs(cc) / np.sqrt(var * float(np.sum(x * x)))
                            ncc[var < 1e-9 * np.max(var)] = 0.0
                            j = int(np.argmax(ncc))
                            nccs.append(float(ncc[j]))
                            lags_ms.append(float((a0 + j + 3000) / fs - u) * 1000.0)
                        break

            rec_max = max(nccs) if nccs else 0.0
            max_ncc_all = max(max_ncc_all, rec_max)
            total_matched += n_ev_inside
            out_recs[tag] = {
                "file": h5p.name,
                "n_logged_emissions": len(emissions),
                "direct_emission_pulse_ncc_median": round(float(np.median(direct_nccs)), 3) if direct_nccs else None,
                "direct_emission_pulse_ncc_max": round(float(max(direct_nccs)), 3) if direct_nccs else None,
                "c62_events_total": len(ev_by_tag.get(tag, [])),
                "c62_events_inside_emissions": n_ev_inside,
                "c62_gong_events_inside_emissions": n_ev_gong_inside,
                "matched_ncc_median": round(float(np.median(nccs)), 3) if nccs else None,
                "matched_ncc_max": round(float(rec_max), 3) if nccs else None,
                "matched_lag_abs_ms_max": round(float(max(abs(v) for v in lags_ms)), 1) if lags_ms else None,
            }

    return {
        "recordings": out_recs,
        "total_c62_events_inside_emissions": total_matched,
        "max_waveform_ncc": round(float(max_ncc_all), 3),
    }
