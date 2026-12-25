"""Finding 6: Repeatable pulse-envelope shift inside fast Dominica codas (>= 5.5 Hz).

Verifies BOTH Hilbert-envelope (XC and ENV) and raw-carrier waveform alignment side by side,
together with a synthetic -8.0 us inserted-delay control:
1. S13 (2014 to 2016, table IPIs, focal-only, deduplicated primary tag per date).
2. S04 (May 2018, independent 60 kHz FLAC + XLS, including amplitude-stable <= 2 dB and
   unclipped subsets, plus per-tag breakdown and exact clipping rate).
3. S07 120 kHz clips (single S13 tag sw061b, labeled as raw-audio cross-check, NOT independent).
"""
from __future__ import annotations

import collections
import importlib.util
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.signal import butter, hilbert, sosfiltfilt
from scipy.stats import binomtest, ttest_1samp

from .loaders import S13_SPLIT_DATE, select_primary_tag_per_date

UP = 32


def _load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _lag_us(a: np.ndarray, b: np.ndarray, fs: float, lim_s: float = 70e-6) -> float:
    n = 1 << int(math.ceil(math.log2(2 * len(a))))
    x = np.fft.rfft(a, n) * np.conj(np.fft.rfft(b, n))
    y = np.zeros(n * UP // 2 + 1, dtype=complex)
    y[:len(x)] = x
    c = np.fft.irfft(y, n * UP)
    k = int(lim_s * fs * UP)
    c = np.concatenate([c[-k:], c[:k + 1]])
    i = int(np.argmax(c))
    d = 0.0
    if 0 < i < len(c) - 1:
        y0, y1, y2 = float(c[i - 1]), float(c[i]), float(c[i + 1])
        denom = y0 - 2.0 * y1 + y2
        if abs(denom) > 1e-18:
            d = 0.5 * (y0 - y2) / denom
    return float((i + d - k) / (fs * UP) * 1e6)


def _frac_shift(x: np.ndarray, us: float, fs: float) -> np.ndarray:
    f = np.fft.rfftfreq(len(x), 1.0 / fs)
    return np.fft.irfft(np.fft.rfft(x) * np.exp(-2j * np.pi * f * us * 1e-6), len(x))


def _waveform_drift_us(segs: list[np.ndarray], ipi_ms: float, fs: float, w_ms: float = 0.40) -> float:
    c = int(0.002 * fs)
    w = int(w_ms * 1e-3 * fs)
    p2 = c + int(round(ipi_ms * 1e-3 * fs))
    win = np.hanning(2 * w + 1)
    res = []
    for ctr in (c, p2):
        arr = np.array([s[ctr - w:ctr + w + 1] * win for s in segs], dtype=float)
        norms = np.linalg.norm(arr, axis=1, keepdims=True)
        norms = np.where(norms > 1e-18, norms, 1.0)
        arr = arr / norms
        ref = arr.mean(axis=0)
        lags = np.zeros(len(arr), dtype=float)
        for _ in range(4):
            lags = np.array([_lag_us(x, ref, fs) for x in arr], dtype=float)
            ref = np.mean([_frac_shift(x, -l, fs) for x, l in zip(arr, lags)], axis=0)
        res.append(lags)
    d = res[1] - res[0]
    m = len(d) // 2
    return float(d[-m:].mean() - d[:m].mean())


def _envelope_p2p1_drift_us(segs: list[np.ndarray], ipi_ms: float, fs: float) -> float | None:
    c = int(0.002 * fs)
    vals = []
    lo_off = int(math.floor(1.8e-3 * fs))
    hi_off = int(math.ceil(7.5e-3 * fs))
    hw = int(round(0.3e-3 * fs))
    for s in segs:
        if c + hi_off + 2 >= len(s):
            return None
        env = np.abs(hilbert(s))
        p1_lo, p1_hi = max(1, c - hw), min(len(env) - 2, c + hw + 1)
        k1 = p1_lo + int(np.argmax(env[p1_lo:p1_hi]))
        t1 = k1 + _parabolic(env, k1)
        p2_lo = max(k1 + 2, int(math.floor(t1 + lo_off)))
        p2_hi = min(len(env) - 2, int(math.ceil(t1 + hi_off)))
        if p2_hi <= p2_lo + 4:
            return None
        k2 = p2_lo + int(np.argmax(env[p2_lo:p2_hi + 1]))
        t2 = k2 + _parabolic(env, k2)
        vals.append((t2 - t1) * 1e6 / fs)
    arr = np.array(vals, dtype=float)
    m = len(arr) // 2
    return float(arr[-m:].mean() - arr[:m].mean())


def _parabolic(y: np.ndarray, k: int) -> float:
    if k <= 0 or k >= len(y) - 1:
        return 0.0
    ym, y0, yp = float(y[k - 1]), float(y[k]), float(y[k + 1])
    denom = ym - 2.0 * y0 + yp
    if abs(denom) < 1e-18:
        return 0.0
    return max(-0.5, min(0.5, 0.5 * (ym - yp) / denom))


def _s13_table_drift(s13_rows: list[dict[str, Any]], use_primary_only: bool) -> dict[str, Any]:
    rows = select_primary_tag_per_date(s13_rows)[1] if use_primary_only else s13_rows
    codas = []
    for r in rows:
        if r["focal"] != "1.0":
            continue
        n = r["nc"]
        if n < 4:
            continue
        ipis = [x for x in r["ipis_raw"][:n] if x is not None and 1.0 <= x <= 7.0]
        if len(ipis) != n or len(r["icis"]) != n - 1:
            continue
        m = n // 2
        drift_us = (float(np.mean(ipis[-m:])) - float(np.mean(ipis[:m]))) * 1000.0
        rate = (n - 1) / r["dur"]
        codas.append({
            "drift_us": drift_us,
            "rate": rate,
            "name": r["name"] or r["tag"],
            "tag": r["tag"],
            "later": r["date"] > S13_SPLIT_DATE,
        })

    def summarize(sel: list[dict[str, Any]]) -> dict[str, Any]:
        vals = np.array([c["drift_us"] for c in sel], dtype=float)
        neg = int(np.sum(vals < -0.1))
        pos = int(np.sum(vals > 0.1))
        by_w: dict[str, list[float]] = collections.defaultdict(list)
        for c in sel:
            by_w[c["name"]].append(c["drift_us"])
        per_w = []
        for nm, vs in sorted(by_w.items(), key=lambda kv: -len(kv[1])):
            if len(vs) < 5:
                continue
            va = np.array(vs, dtype=float)
            wn, wp = int(np.sum(va < -0.1)), int(np.sum(va > 0.1))
            per_w.append({
                "whale": nm,
                "n": int(len(vs)),
                "frac_neg": round(wn / max(wn + wp, 1), 3),
                "median_us": round(float(np.median(va)), 2),
            })
        n_neg_w = sum(1 for w in per_w if w["frac_neg"] > 0.5)
        fnegs = [w["frac_neg"] for w in per_w]
        meds = [w["median_us"] for w in per_w]
        return {
            "n_codas": int(len(sel)),
            "neg_count": neg,
            "pos_count": pos,
            "frac_neg": round(neg / max(neg + pos, 1), 4),
            "median_us": round(float(np.median(vals)), 2) if len(vals) else None,
            "mean_us": round(float(np.mean(vals)), 2) if len(vals) else None,
            "n_whales_ge5": int(len(per_w)),
            "whales_majority_neg": int(n_neg_w),
            "whale_sign_test_p": round(float(binomtest(n_neg_w, len(per_w)).pvalue), 5) if per_w else None,
            "whale_mean_frac_neg": round(float(np.mean(fnegs)), 4) if fnegs else None,
            "whale_ttest_p": round(float(ttest_1samp(fnegs, 0.5).pvalue), 6) if len(fnegs) >= 2 else None,
            "whale_median_drift_mean_us": round(float(np.mean(meds)), 2) if meds else None,
            "per_whale": per_w,
        }

    return {
        "fast_all": summarize([c for c in codas if c["rate"] >= 5.5]),
        "fast_later": summarize([c for c in codas if c["rate"] >= 5.5 and c["later"]]),
        "slow_all": summarize([c for c in codas if c["rate"] < 5.5]),
    }


def _summarize_audio_rows(rows: list[dict[str, Any]], key: str) -> dict[str, Any]:
    vals = np.array([r[key] for r in rows if r.get(key) is not None and math.isfinite(r[key])], dtype=float)
    if len(vals) == 0:
        return {"n": 0, "neg": 0, "frac_neg": None, "median_us": None, "mean_us": None}
    neg = int(np.sum(vals < 0.0))
    return {
        "n": int(len(vals)),
        "neg": neg,
        "frac_neg": round(neg / len(vals), 4),
        "median_us": round(float(np.median(vals)), 2),
        "mean_us": round(float(np.mean(vals)), 2),
    }


def run_f06_s04(
    s04_dir: Path,
    s04_manifest: Path,
    c55_helper_path: Path,
) -> dict[str, Any]:
    """Run envelope (XC, ENV) vs raw-carrier waveform alignment on May 2018 S04 audio."""
    import soundfile as sf

    st = _load_module(c55_helper_path, "c55_io")
    man = json.loads(s04_manifest.read_text(encoding="utf-8"))
    entries = man if isinstance(man, list) else next(v for v in man.values() if isinstance(v, list))
    rows = []
    for ent in entries:
        _, recs = st.process_s04_file(s04_dir, ent)
        x, fs = sf.read(str(s04_dir / ent["flac_file"]), dtype="float64", always_2d=True)
        fs = float(fs)
        filt = sosfiltfilt(st.make_bandpass_sos(fs), x[:, 0] - np.mean(x[:, 0]))
        for rec, ck in recs:
            if rec["iqr_xc"] > 0.25 or rec["iqr_env"] > 0.25:
                continue
            a, b = int(0.002 * fs), int(0.0105 * fs)
            tp = [int(c["tp_prim"]) for c in ck]
            if min(tp) - a < 0 or max(tp) + b > len(filt):
                continue
            segs = [filt[t - a:t + b].copy() for t in tp]
            ipi = float(rec["med_xc"])
            m = len(segs) // 2
            # Half-to-half p1 RMS amplitude change in dB
            w_amp = int(0.0004 * fs)
            rms_vals = [math.sqrt(float(np.mean(s[a - w_amp:a + w_amp + 1] ** 2))) for s in segs]
            amp_db = abs(20.0 * math.log10(max(float(np.mean(rms_vals[-m:])), 1e-12) / max(float(np.mean(rms_vals[:m])), 1e-12)))

            # True -8.0 us shift inserted after mid-IPI in the second half of the coda
            cut = a + int(ipi / 2.0 * 1e-3 * fs)
            shifted = []
            for i, s in enumerate(segs):
                if i >= len(segs) - m:
                    q = _frac_shift(s, -8.0, fs)
                    s = np.concatenate([s[:cut], q[cut:]])
                shifted.append(s)

            def calc_xc(ss):
                vs = []
                for s in ss:
                    res = st.estimate_xc(s, a, fs)
                    if res is None:
                        return None
                    vs.append(res["ipi_ms"] * 1000.0)
                va = np.array(vs, dtype=float)
                mm = len(va) // 2
                return float(va[-mm:].mean() - va[:mm].mean())

            xc_d = calc_xc(segs)
            xc_i = calc_xc(shifted)
            env_d = _envelope_p2p1_drift_us(segs, ipi, fs)
            wf_d = _waveform_drift_us(segs, ipi, fs, w_ms=0.40)
            wf_s = _waveform_drift_us(segs, ipi, fs, w_ms=0.25)
            wf_i = _waveform_drift_us(shifted, ipi, fs, w_ms=0.40)
            rows.append({
                "id": rec["group_id"],
                "tag": rec["tag"],
                "rapid": bool(rec["is_rapid"]),
                "clip": bool(rec["any_clip"]),
                "amp_delta_db": amp_db,
                "xc": xc_d,
                "env": env_d,
                "wf": wf_d,
                "wf_short": wf_s,
                "xc_shift_rec": (xc_i - xc_d) if (xc_i is not None and xc_d is not None) else None,
                "wf_shift_rec": wf_i - wf_d,
            })

    fast = [r for r in rows if r["rapid"]]
    slow = [r for r in rows if not r["rapid"]]
    fast_unclip = [r for r in fast if not r["clip"]]
    fast_amp2 = [r for r in fast if r["amp_delta_db"] <= 2.0]
    fast_clean = [r for r in fast if not r["clip"] and r["amp_delta_db"] <= 2.0]

    by_tag = {}
    for tg in sorted({r["tag"] for r in fast}):
        sub = [r for r in fast if r["tag"] == tg]
        by_tag[tg] = {
            "n": len(sub),
            "xc": _summarize_audio_rows(sub, "xc"),
            "env": _summarize_audio_rows(sub, "env"),
            "wf": _summarize_audio_rows(sub, "wf"),
        }

    return {
        "n_clean_total": len(rows),
        "n_fast": len(fast),
        "n_slow": len(slow),
        "fast_clip_rate": round(sum(r["clip"] for r in fast) / max(len(fast), 1), 4),
        "all_clean_clip_rate": round(sum(r["clip"] for r in rows) / max(len(rows), 1), 4),
        "fast_all": {
            "xc": _summarize_audio_rows(fast, "xc"),
            "env": _summarize_audio_rows(fast, "env"),
            "wf_0p40ms": _summarize_audio_rows(fast, "wf"),
            "wf_0p25ms": _summarize_audio_rows(fast, "wf_short"),
            "inserted_minus8us_xc_recovery": _summarize_audio_rows(fast, "xc_shift_rec"),
            "inserted_minus8us_wf_recovery": _summarize_audio_rows(fast, "wf_shift_rec"),
        },
        "fast_amp_stable_le2db": {
            "n": len(fast_amp2),
            "xc": _summarize_audio_rows(fast_amp2, "xc"),
            "env": _summarize_audio_rows(fast_amp2, "env"),
            "wf_0p40ms": _summarize_audio_rows(fast_amp2, "wf"),
        },
        "fast_unclipped": {
            "n": len(fast_unclip),
            "xc": _summarize_audio_rows(fast_unclip, "xc"),
            "env": _summarize_audio_rows(fast_unclip, "env"),
            "wf_0p40ms": _summarize_audio_rows(fast_unclip, "wf"),
        },
        "fast_unclipped_and_amp_le2db": {
            "n": len(fast_clean),
            "xc": _summarize_audio_rows(fast_clean, "xc"),
            "wf_0p40ms": _summarize_audio_rows(fast_clean, "wf"),
        },
        "slow_control": {
            "xc": _summarize_audio_rows(slow, "xc"),
            "env": _summarize_audio_rows(slow, "env"),
            "wf_0p40ms": _summarize_audio_rows(slow, "wf"),
        },
        "fast_by_tag": by_tag,
    }


def run_f06_s07_120khz(
    s07_dir: Path,
    coda_table_path: Path,
    c55_helper_path: Path,
) -> dict[str, Any]:
    """Run XC vs waveform alignment on S07 120 kHz clips (cross-check of tag sw061b)."""
    import soundfile as sf

    st = _load_module(c55_helper_path, "c55_io_s07")
    table = json.loads(coda_table_path.read_text(encoding="utf-8"))
    clicks_by_clip: dict[int, list[dict[str, Any]]] = collections.defaultdict(list)
    for c in table["h120_clicks"]:
        clicks_by_clip[int(c["clip_id"])].append(c)

    codas_meta = [
        c for c in table.get("codas", [])
        if c.get("source") == "S07" and c.get("fs") == 120000
        and c.get("iqr_xc", 9.0) <= 0.25 and c.get("iqr_env", 9.0) <= 0.25
    ]
    rows = []
    # Map clip_id -> wav path
    wav_map = {}
    for p in s07_dir.glob("*.wav"):
        stem = p.stem
        if stem.isdigit():
            wav_map[int(stem)] = p

    for cm in codas_meta:
        cid = int(cm["clip_id"])
        wp = wav_map.get(cid)
        if wp is None:
            continue
        cks = sorted(clicks_by_clip.get(cid, []), key=lambda x: x["t_s"])
        if len(cks) < 4:
            continue
        x, fs = sf.read(str(wp), dtype="float64", always_2d=True)
        fs = float(fs)
        if fs < 100000.0:
            continue
        ch_idx = int(cks[0].get("prim_idx", 0))
        sig = x[:, ch_idx] if ch_idx < x.shape[1] else x[:, 0]
        filt = sosfiltfilt(st.make_bandpass_sos(fs), sig - np.mean(sig))
        a, b = int(0.002 * fs), int(0.0105 * fs)
        tp = [int(c.get("tp_prim", round(c["t_s"] * fs))) for c in cks]
        if min(tp) - a < 0 or max(tp) + b > len(filt):
            continue
        segs = [filt[t - a:t + b].copy() for t in tp]
        ipi = float(cm["med_xc"])
        m = len(segs) // 2
        cut = a + int(ipi / 2.0 * 1e-3 * fs)
        shifted = []
        for i, s in enumerate(segs):
            if i >= len(segs) - m:
                q = _frac_shift(s, -8.0, fs)
                s = np.concatenate([s[:cut], q[cut:]])
            shifted.append(s)

        def calc_xc(ss):
            vs = []
            for s in ss:
                res = st.estimate_xc(s, a, fs)
                if res is None:
                    return None
                vs.append(res["ipi_ms"] * 1000.0)
            va = np.array(vs, dtype=float)
            mm = len(va) // 2
            return float(va[-mm:].mean() - va[:mm].mean())

        xc_d = calc_xc(segs)
        xc_i = calc_xc(shifted)
        wf_d = _waveform_drift_us(segs, ipi, fs, w_ms=0.40)
        wf_i = _waveform_drift_us(shifted, ipi, fs, w_ms=0.40)
        rows.append({
            "clip_id": cid,
            "split": str(cm.get("split", "")),
            "rapid": bool(cm.get("is_rapid", False)),
            "xc": xc_d,
            "wf": wf_d,
            "xc_shift_rec": (xc_i - xc_d) if (xc_i is not None and xc_d is not None) else None,
            "wf_shift_rec": wf_i - wf_d,
        })

    fast = [r for r in rows if r["rapid"]]
    fast_dev = [r for r in fast if r["split"] == "dev"]
    fast_hold = [r for r in fast if r["split"] == "holdout"]
    return {
        "note": "Raw-audio cross-check of S13 tag sw061b (2015-03-02). Not an independent corpus.",
        "n_codas": len(rows),
        "n_fast": len(fast),
        "fast": {
            "xc": _summarize_audio_rows(fast, "xc"),
            "wf_0p40ms": _summarize_audio_rows(fast, "wf"),
            "inserted_minus8us_xc_recovery": _summarize_audio_rows(fast, "xc_shift_rec"),
            "inserted_minus8us_wf_recovery": _summarize_audio_rows(fast, "wf_shift_rec"),
        },
        "fast_dev_split": {
            "xc": _summarize_audio_rows(fast_dev, "xc"),
            "wf_0p40ms": _summarize_audio_rows(fast_dev, "wf"),
        },
        "fast_holdout_split": {
            "xc": _summarize_audio_rows(fast_hold, "xc"),
            "wf_0p40ms": _summarize_audio_rows(fast_hold, "wf"),
        },
    }


def run_f06_csv_part(s13_rows: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "finding": "f06_pulse_envelope_shift",
        "s13_table_primary_tag": _s13_table_drift(s13_rows, use_primary_only=True),
        "s13_table_all_tags": _s13_table_drift(s13_rows, use_primary_only=False),
    }
