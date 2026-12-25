#!/usr/bin/env python3
"""Adversarial tamper test for scripts/verify_results.py.

Confirms that:
1. Untouched results/ passes verify_results.py (exit 0).
2. Every single adversarial mutation across Findings 1 through 8 makes
   verify_results.py FAIL (exit non-zero).
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Callable

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
VERIFIER = ROOT / "scripts" / "verify_results.py"


def _mutate(tmp: Path, filename: str, fn: Callable[[dict], None]) -> Path:
    dest = tmp / filename
    data = json.loads(dest.read_text(encoding="utf-8"))
    fn(data)
    dest.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return tmp


def _run_verifier(d: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(VERIFIER), str(d)],
        capture_output=True,
        text=True,
    )


def main() -> int:
    # 1. Baseline must PASS
    base = _run_verifier(RESULTS)
    if base.returncode != 0:
        print("BASELINE FAILED UNEXPECTEDLY:")
        print(base.stdout)
        return 1
    print("[PASS] baseline untouched results/ verified cleanly.")

    # 2. Adversarial tamper mutations covering Findings 1 through 8
    mutations: list[tuple[str, str, Callable[[dict], None]]] = [
        ("f01_flip_2014_r", "f01_tempo_rhythm_stretch.json", lambda d: d["dominica_ec1_113"]["chronological_2014_2016"]["adjacent_coda_centered"].__setitem__("r", -0.62)),
        ("f01_set_shuffle_p_0p9", "f01_tempo_rhythm_stretch.json", lambda d: d["dominica_ec1_113"]["chronological_2014_2016"]["adjacent_shuffle_null"].__setitem__("p_one_sided", 0.9)),
        ("f01_break_focal_ci", "f01_tempo_rhythm_stretch.json", lambda d: d["dominica_ec1_113"]["s13_primary_focal_only"]["adjacent_coda_centered"].__setitem__("ci95", [-0.1, 0.7])),
        ("f02_pali_ci_cross_zero", "f02_menzerath_by_clan.json", lambda d: d["post_cutoff_clans"]["PALI"].__setitem__("ci95", [-0.05, 1.01])),
        ("f02_ec2_wrong_ocean", "f02_menzerath_by_clan.json", lambda d: d.__setitem__("ec2_ocean", "Pacific")),
        ("f02_reg_fake_inversion", "f02_menzerath_by_clan.json", lambda d: d["post_cutoff_clans"]["REG"].__setitem__("ci95", [-0.4, -0.05])),
        ("f03_flip_ratio", "f03_sympatric_timing_precision.json", lambda d: d["gal_post_cutoff"].__setitem__("jitter_ratio_po_over_reg", 0.85)),
        ("f03_set_p_0p9", "f03_sympatric_timing_precision.json", lambda d: d["gal_post_cutoff"].__setitem__("p_ratio_gt_1", 0.9)),
        ("f04_few_dates_above_null", "f04_synchronous_onsets.json", lambda d: d["s13_labeled_pm2s"].__setitem__("dates_above_null", 5)),
        ("f04_fake_s05_chorus", "f04_synchronous_onsets.json", lambda d: (d["label_free_s05_pm2s"].__setitem__("ratio", 3.2), d["label_free_s05_pm2s"].__setitem__("p_one_sided", 0.001))),
        ("f05_low_ct8_collapse", "f05_speaker_mixing_illusion.json", lambda d: d["alphabets"]["ct8"]["dirichlet_chronological"].__setitem__("collapse_pct", 15.0)),
        ("f05_break_chunk_control", "f05_speaker_mixing_illusion.json", lambda d: d["alphabets"]["km8"]["chunk_length_control"].__setitem__("mean_gain", 0.01)),
        ("f06_s13_few_whales", "f06_s13_table.json", lambda d: d["s13_table_all_tags"]["fast_all"].__setitem__("whales_majority_neg", 4)),
        ("f06_s04_flip_xc", "f06_s04_audio.json", lambda d: d["fast_all"]["xc"].__setitem__("median_us", 6.62)),
        ("f06_s04_fake_carrier_shorten", "f06_s04_audio.json", lambda d: d["fast_all"]["wf_0p40ms"].__setitem__("median_us", -6.0)),
        ("f06_s04_break_synth_ctrl", "f06_s04_audio.json", lambda d: d["fast_all"]["inserted_minus8us_wf_recovery"].__setitem__("median_us", 0.0)),
        ("f06_s07_fake_carrier_shorten", "f06_s07_120khz.json", lambda d: d["fast"]["wf_0p40ms"].__setitem__("median_us", -5.0)),
        ("f06_s07_break_synth_ctrl", "f06_s07_120khz.json", lambda d: d["fast"]["inserted_minus8us_xc_recovery"].__setitem__("median_us", 0.0)),
        ("f07_c14_flip_r", "f07_csv.json", lambda d: d["c14_zipf_vs_dim"]["post_cutoff"]["s02_only_7_clans"].__setitem__("r_zipf_pr", 0.73)),
        ("f07_c14_p_0p9", "f07_csv.json", lambda d: d["c14_zipf_vs_dim"]["post_cutoff"]["all_9_clans"].__setitem__("p_perm_one_sided", 0.9)),
        ("f07_endings_fake_short_restarts", "f07_csv.json", lambda d: d["endings_negative"].__setitem__("s13_short_restarts_lt_1s", 25)),
        ("f07_endings_fake_gap_p", "f07_csv.json", lambda d: d["endings_negative"]["prior_context_tests"]["prev_gap_vs_rem"].__setitem__("p_two_sided", 0.001)),
        ("f07_c59_p_0p9", "f07_c59_audio.json", lambda d: d.__setitem__("fisher_p_two_sided", 0.9)),
        ("f08_s01_zero_hyphens", "f08_csv.json", lambda d: d["s01_dominica"].__setitem__("hyphen_date_rows", 0)),
        ("f08_s05_low_slot_match", "f08_csv.json", lambda d: d["s05_segment_whale_slots"].__setitem__("slot_reproduced_pct", 50.0)),
        ("f08_s03_present_pk2", "f08_csv.json", lambda d: d["s03_vowel_pk2"]["vowel_vs_mean_pk2"]["a"].__setitem__("present_pk2", 50)),
        ("f08_s07_high_48k_match", "f08_s07_audit.json", lambda d: d["pattern_match_by_stratum"]["2ch_48000Hz"].__setitem__("pct", 85.0)),
        ("f08_whalesonic_low_ncc", "f08_whalesonic_audit.json", lambda d: d.__setitem__("max_waveform_ncc", 0.15)),
    ]

    missed = 0
    for name, fname, fn in mutations:
        with tempfile.TemporaryDirectory() as td:
            tpath = Path(td)
            for p in RESULTS.glob("*.json"):
                shutil.copy2(p, tpath / p.name)
            _mutate(tpath, fname, fn)
            res = _run_verifier(tpath)
            if res.returncode == 0:
                print(f"[MISS] tamper '{name}' was NOT caught!")
                missed += 1
            else:
                print(f"[CAUGHT] {name}")

    print(f"\nTamper summary: {len(mutations) - missed}/{len(mutations)} caught, {missed} missed.")
    return 1 if missed else 0


if __name__ == "__main__":
    sys.exit(main())
