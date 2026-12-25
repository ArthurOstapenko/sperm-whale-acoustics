#!/usr/bin/env python3
"""Verify substantive scientific assertions across all aggregate result JSONs.

Exits 0 only if every assertion passes. Prints clear PASS/FAIL diagnostics.
Tested adversarially by scripts/tamper_test.py.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any


def _load(d: Path, name: str) -> dict[str, Any]:
    p = d / name
    return json.loads(p.read_text(encoding="utf-8"))


def run_checks(results_dir: Path) -> list[tuple[str, bool, str]]:
    checks: list[tuple[str, bool, str]] = []

    def chk(name: str, ok: bool, detail: str) -> None:
        checks.append((name, bool(ok), detail))

    # --- Finding 1: Tempo stretches rhythm unevenly inside a single coda type ---
    f1 = _load(results_dir, "f01_tempo_rhythm_stretch.json")
    d14 = f1["dominica_ec1_113"]["chronological_2014_2016"]
    dfoc = f1["dominica_ec1_113"]["s13_primary_focal_only"]
    d10 = f1["dominica_ec1_113"]["sorted_2010_caveat"]
    chk(
        "f01_dom_2014_2016_adj_positive",
        d14["adjacent_coda_centered"]["r"] > 0.45
        and d14["adjacent_coda_centered"]["ci95"][0] > 0.20
        and d14["adjacent_shuffle_null"]["p_one_sided"] < 0.01,
        f"r={d14['adjacent_coda_centered']['r']} ci={d14['adjacent_coda_centered']['ci95']} p={d14['adjacent_shuffle_null']['p_one_sided']}",
    )
    chk(
        "f01_s13_focal_only_adj_positive",
        dfoc["adjacent_coda_centered"]["r"] > 0.45
        and dfoc["adjacent_coda_centered"]["ci95"][0] > 0.10
        and dfoc["adjacent_shuffle_null"]["p_one_sided"] < 0.01,
        f"r={dfoc['adjacent_coda_centered']['r']} ci={dfoc['adjacent_coda_centered']['ci95']} p={dfoc['adjacent_shuffle_null']['p_one_sided']}",
    )
    chk(
        "f01_2010_sorted_caveat_adj_null",
        d10["adjacent_coda_centered"]["ci95"][0] <= 0.0 <= d10["adjacent_coda_centered"]["ci95"][1],
        f"ci={d10['adjacent_coda_centered']['ci95']}",
    )
    pac = f1["pacific_within_type"]["post_cutoff"]
    chk(
        "f01_po_reversal_collapses_by_type",
        pac["gal_reg_minus_po_within_date_and_type"]["ci95"][0] <= 0.0
        <= pac["gal_reg_minus_po_within_date_and_type"]["ci95"][1],
        f"ci={pac['gal_reg_minus_po_within_date_and_type']['ci95']}",
    )
    chk(
        "f01_ri_6c_departs_from_uniform_null",
        pac["cells"]["RI_6c"]["within_date_and_type"]["r_pos"] > 0.70
        and pac["cells"]["RI_6c"]["uniform_tempo_null_by_date"]["r_pos"] < 0.0,
        f"obs={pac['cells']['RI_6c']['within_date_and_type']['r_pos']} null={pac['cells']['RI_6c']['uniform_tempo_null_by_date']['r_pos']}",
    )

    # --- Finding 2: Clan-level diversity of Menzerath's law ---
    f2 = _load(results_dir, "f02_menzerath_by_clan.json")
    chk("f02_ec2_counted_caribbean", f2["ec2_ocean"] == "Caribbean" and f2["n_clans"] == 9, f"ocean={f2['ec2_ocean']} n={f2['n_clans']}")
    expected_six = {"EC2", "PALI", "PO", "RI", "SH", "SI"}
    pc = f2["post_cutoff_clans"]
    actual_six = {
        cl for cl, v in pc.items()
        if v["ci95"][0] > 0.0 and v["ci95"][1] < v["const_duration_null_ci95"][0]
    }
    chk(
        "f02_six_clans_non_trivial_compression",
        actual_six == expected_six,
        f"actual={sorted(actual_six)} expected={sorted(expected_six)}",
    )
    chk(
        "f02_fp_and_reg_cross_zero",
        pc["FP"]["ci95"][0] <= 0.0 <= pc["FP"]["ci95"][1]
        and pc["REG"]["ci95"][0] <= 0.0 <= pc["REG"]["ci95"][1],
        f"FP={pc['FP']['ci95']} REG={pc['REG']['ci95']}",
    )
    chk(
        "f02_ec1_near_const_duration",
        pc["EC1"]["ci95"][0] <= pc["EC1"]["const_duration_null_mean"] <= pc["EC1"]["ci95"][1],
        f"EC1={pc['EC1']['ci95']} null={pc['EC1']['const_duration_null_mean']}",
    )

    # --- Finding 3: Sympatric timing precision in Galapagos ---
    f3 = _load(results_dir, "f03_sympatric_timing_precision.json")
    g3p = f3["gal_post_cutoff"]
    g3a = f3["gal_all_dates"]
    chk(
        "f03_gal_post_cutoff_reg_tighter",
        g3p["jitter_ratio_po_over_reg"] > 2.0
        and g3p["jitter_ratio_ci95"][0] > 1.8
        and g3p["p_ratio_gt_1"] < 0.01,
        f"ratio={g3p['jitter_ratio_po_over_reg']} ci={g3p['jitter_ratio_ci95']} p={g3p['p_ratio_gt_1']}",
    )
    chk(
        "f03_gal_all_dates_reg_tighter",
        g3a["jitter_ratio_po_over_reg"] > 1.8
        and g3a["jitter_ratio_ci95"][0] > 1.5
        and g3a["p_ratio_gt_1"] < 0.01,
        f"ratio={g3a['jitter_ratio_po_over_reg']} ci={g3a['jitter_ratio_ci95']} p={g3a['p_ratio_gt_1']}",
    )

    # --- Finding 4: Near-synchronous coda onsets and S05 negative result ---
    f4 = _load(results_dir, "f04_synchronous_onsets.json")
    s13_2 = f4["s13_labeled_pm2s"]
    chk(
        "f04_s13_excess_onsets_pm2s",
        s13_2["dates_above_null"] >= 12
        and 1.8 <= s13_2["all_dates_ratio"] <= 4.0
        and s13_2["all_dates_ratio_ci95"][0] > 1.5
        and 2.0 <= s13_2["later_dates_ratio"] <= 4.5,
        f"above={s13_2['dates_above_null']}/{s13_2['n_dates']} all={s13_2['all_dates_ratio']} later={s13_2['later_dates_ratio']}",
    )
    lf13 = f4["label_free_power_check_s13_pm2s"]
    lf05_2 = f4["label_free_s05_pm2s"]
    lf05_4 = f4["label_free_s05_pm4s"]
    chk(
        "f04_s05_negative_with_s13_power",
        lf13["ratio"] > 1.5 and lf13["p_one_sided"] < 0.01
        and lf05_2["ratio"] < 1.15 and lf05_2["p_one_sided"] > 0.10
        and lf05_4["ratio"] < 1.15 and lf05_4["p_one_sided"] > 0.10,
        f"s13={lf13['ratio']}(p={lf13['p_one_sided']}) s05_2s={lf05_2['ratio']}(p={lf05_2['p_one_sided']}) s05_4s={lf05_4['ratio']}(p={lf05_4['p_one_sided']})",
    )

    # --- Finding 5: Speaker mixing inflates second-order structure ---
    f5 = _load(results_dir, "f05_speaker_mixing_illusion.json")
    for sym in ("ct8", "km8"):
        al = f5["alphabets"][sym]
        dc = al["dirichlet_chronological"]
        chk(
            f"f05_{sym}_collapse_and_controls",
            dc["collapse_pct"] >= 85.0
            and dc["collapse_pct_ci95"][0] >= 75.0
            and al["lodo_all_14_dates"]["collapse_pct"] >= 85.0
            and al["chunk_length_control"]["mean_gain"] >= 0.7 * dc["pooled_gain"]
            and al["train_subsample_control"]["mean_gain"] >= 0.7 * dc["pooled_gain"],
            f"col={dc['collapse_pct']}% lodo={al['lodo_all_14_dates']['collapse_pct']}% chunk={al['chunk_length_control']['mean_gain']}",
        )

    # --- Finding 6: Pulse-envelope shift vs raw-carrier waveform alignment ---
    f6_tab = _load(results_dir, "f06_s13_table.json")
    fa = f6_tab["s13_table_all_tags"]["fast_all"]
    fp = f6_tab["s13_table_primary_tag"]["fast_all"]
    sa = f6_tab["s13_table_all_tags"]["slow_all"]
    chk(
        "f06_s13_whale_level_drift",
        fa["whales_majority_neg"] == fa["n_whales_ge5"] and fa["n_whales_ge5"] >= 12
        and fa["whale_sign_test_p"] < 0.005 and fa["median_us"] < -4.0
        and fp["whales_majority_neg"] == fp["n_whales_ge5"] and fp["whale_sign_test_p"] < 0.005
        and sa["whale_sign_test_p"] > 0.20,
        f"all={fa['whales_majority_neg']}/{fa['n_whales_ge5']}(p={fa['whale_sign_test_p']}) prim={fp['whales_majority_neg']}/{fp['n_whales_ge5']}",
    )
    f6_s04 = _load(results_dir, "f06_s04_audio.json")
    s04f = f6_s04["fast_all"]
    chk(
        "f06_s04_envelope_shifts_carrier_does_not_shorten",
        s04f["xc"]["median_us"] < -4.0
        and s04f["env"]["median_us"] < -4.0
        and s04f["wf_0p40ms"]["median_us"] > 0.0
        and s04f["wf_0p25ms"]["median_us"] > 0.0
        and -9.5 <= s04f["inserted_minus8us_xc_recovery"]["median_us"] <= -6.5
        and -9.5 <= s04f["inserted_minus8us_wf_recovery"]["median_us"] <= -6.5,
        f"xc={s04f['xc']['median_us']} wf={s04f['wf_0p40ms']['median_us']} ctrl_xc={s04f['inserted_minus8us_xc_recovery']['median_us']} ctrl_wf={s04f['inserted_minus8us_wf_recovery']['median_us']}",
    )
    chk(
        "f06_s04_amp_stable_and_unclipped_hold",
        f6_s04["fast_amp_stable_le2db"]["xc"]["median_us"] < -4.0
        and f6_s04["fast_amp_stable_le2db"]["wf_0p40ms"]["median_us"] > 0.0
        and f6_s04["fast_unclipped"]["xc"]["median_us"] < -4.0
        and f6_s04["fast_unclipped"]["wf_0p40ms"]["median_us"] > 0.0
        and 0.30 <= f6_s04["all_clean_clip_rate"] <= 0.60,
        f"amp_xc={f6_s04['fast_amp_stable_le2db']['xc']['median_us']} unclip_wf={f6_s04['fast_unclipped']['wf_0p40ms']['median_us']} clip={f6_s04['all_clean_clip_rate']}",
    )
    f6_s07 = _load(results_dir, "f06_s07_120khz.json")
    s07f = f6_s07["fast"]
    chk(
        "f06_s07_120khz_crosscheck",
        f6_s07["n_fast"] >= 20
        and s07f["xc"]["median_us"] < -4.0
        and s07f["wf_0p40ms"]["median_us"] > 0.0
        and -9.5 <= s07f["inserted_minus8us_xc_recovery"]["median_us"] <= -6.5
        and -9.5 <= s07f["inserted_minus8us_wf_recovery"]["median_us"] <= -6.5,
        f"n_fast={f6_s07['n_fast']} xc={s07f['xc']['median_us']} wf={s07f['wf_0p40ms']['median_us']} ctrl_wf={s07f['inserted_minus8us_wf_recovery']['median_us']}",
    )

    # --- Finding 7: C14, Endings negative result, C59 species separation ---
    f7c = _load(results_dir, "f07_csv.json")
    c14p = f7c["c14_zipf_vs_dim"]["post_cutoff"]
    chk(
        "f07a_c14_zipf_vs_dim",
        c14p["s02_only_7_clans"]["r_zipf_pr"] < -0.60
        and c14p["s02_only_7_clans"]["p_exact_one_sided"] < 0.05
        and c14p["all_9_clans"]["r_zipf_pr"] < -0.70
        and c14p["all_9_clans"]["p_perm_one_sided"] < 0.01,
        f"s02_r={c14p['s02_only_7_clans']['r_zipf_pr']}(p={c14p['s02_only_7_clans']['p_exact_one_sided']}) all9_r={c14p['all_9_clans']['r_zipf_pr']}(p={c14p['all_9_clans']['p_perm_one_sided']})",
    )
    end = f7c["endings_negative"]
    pcx = end["prior_context_tests"]
    tr = end["deceleration_stop_transfer"]
    chk(
        "f07b_endings_negative_core",
        end["s13_short_restarts_lt_1s"] <= 2
        and pcx["prev_gap_vs_rem"]["p_two_sided"] > 0.10
        and pcx["prev_gap_vs_stop_now"]["p_two_sided"] > 0.10
        and pcx["prev_dur_vs_rem"]["p_two_sided"] > 0.10
        and pcx["prev_same_whale_vs_hit_le2"]["p_two_sided"] > 0.10
        and tr["pacific_holdout"]["gain_b1_minus_b2"] <= 0.0
        and tr["galapagos_s03"]["gain_b1_minus_b2"] <= 0.0
        and end["swd_vs_s13_exact_fraction"] > 0.98,
        f"short={end['s13_short_restarts_lt_1s']} p_gap={pcx['prev_gap_vs_rem']['p_two_sided']} pac_gain={tr['pacific_holdout']['gain_b1_minus_b2']}",
    )
    f7_c59 = _load(results_dir, "f07_c59_audio.json")
    chk(
        "f07c_c59_clean_species_separation",
        set(f7_c59["contaminated_neg_removed"]) == {164, 305, 1063}
        and f7_c59["duplicate_pm_removed_count"] >= 10
        and f7_c59["clean_pm_rate"] > f7_c59["clean_neg_rate"]
        and f7_c59["fisher_p_two_sided"] < 0.02,
        f"pm={f7_c59['clean_pm_pass']}/{f7_c59['clean_pm_eligible']} neg={f7_c59['clean_neg_pass']}/{f7_c59['clean_neg_eligible']} p={f7_c59['fisher_p_two_sided']}",
    )

    # --- Finding 8: Public dataset quality audit ---
    f8 = _load(results_dir, "f08_csv.json")
    chk(
        "f08_s01_mixed_dates_and_sorting",
        f8["s01_dominica"]["total_rows"] == 8719
        and f8["s01_dominica"]["hyphen_date_rows"] == 1922
        and f8["s01_dominica"]["bad_date_rows"] == 0
        and f8["s01_dominica"]["pre_2011_click_steps_up"] > 4 * f8["s01_dominica"]["pre_2011_click_steps_down"],
        f"hyphen={f8['s01_dominica']['hyphen_date_rows']} up/down={f8['s01_dominica']['pre_2011_click_steps_up']}/{f8['s01_dominica']['pre_2011_click_steps_down']}",
    )
    ov = f8["caribbean_overlap_and_swd_split"]
    chk(
        "f08_caribbean_overlap_and_swd_split",
        ov["s13_in_swd_pct"] > 90.0
        and ov["s01_2014_onward_pct"] > 98.0
        and ov["swd_alpha_late_earlier_pct"] > 35.0,
        f"s13_in_swd={ov['s13_in_swd_pct']}% s01_in_s13={ov['s01_2014_onward_pct']}% swd_early={ov['swd_alpha_late_earlier_pct']}%",
    )
    chk(
        "f08_s05_slot_counter",
        f8["s05_segment_whale_slots"]["slot_reproduced_pct"] > 94.0
        and f8["s05_segment_whale_slots"]["seg2_overlap_pct"] > 99.0,
        f"slot={f8['s05_segment_whale_slots']['slot_reproduced_pct']}%",
    )
    dt = f8["s13_dual_tag"]
    sw100 = next((r for r in dt["alignment_table"] if r["pair"] == "sw100a/sw100b"), None)
    chk(
        "f08_s13_dual_tag_audit",
        dt["inter_tag_agreement_pct"] > 88.0
        and dt["cohens_kappa"] > 0.75
        and dt["dual_focal_both_pct"] > 18.0
        and dt["nonfocal_buckets_split"] >= 60
        and dt["sw119_shared_codas"] >= 70
        and sw100 is not None and abs(sw100["drift_ppm"]) > 3000.0,
        f"agree={dt['inter_tag_agreement_pct']}% kappa={dt['cohens_kappa']} focal_both={dt['dual_focal_both_pct']}%",
    )
    vp = f8["s03_vowel_pk2"]["vowel_vs_mean_pk2"]
    chk(
        "f08_s03_a_missing_pk2",
        vp["a"]["missing_pk2"] > 100 and vp["a"]["present_pk2"] == 0
        and vp["i"]["missing_pk2"] == 0 and vp["?"]["missing_pk2"] == 0,
        f"a={vp['a']} i={vp['i']}",
    )
    s2g = f8["s02_grid_and_reg_wcc"]
    chk(
        "f08_s02_grid_and_reg_wcc",
        s2g["grid_by_clan"]["FP"]["pct_5ms"] > 20.0
        and s2g["reg_late_low_wcc_pct"] > 60.0,
        f"FP_5ms={s2g['grid_by_clan']['FP']['pct_5ms']}% reg_low_wcc={s2g['reg_late_low_wcc_pct']}%",
    )
    f8_s07 = _load(results_dir, "f08_s07_audit.json")
    chk(
        "f08_s07_48khz_mismatch_and_sw061b",
        f8_s07["pattern_match_by_stratum"]["2ch_48000Hz"]["pct"] < 10.0
        and f8_s07["pattern_match_by_stratum"]["2ch_120000Hz"]["pct"] > 80.0
        and f8_s07["h120_matched_tags"].get("sw061b", 0) >= 80,
        f"48k={f8_s07['pattern_match_by_stratum']['2ch_48000Hz']['pct']}% sw061b={f8_s07['h120_matched_tags']}",
    )
    f8_ws = _load(results_dir, "f08_whalesonic_audit.json")
    chk(
        "f08_whalesonic_loudspeaker_emissions",
        f8_ws["total_c62_events_inside_emissions"] >= 18
        and f8_ws["max_waveform_ncc"] >= 0.90,
        f"matched={f8_ws['total_c62_events_inside_emissions']} max_ncc={f8_ws['max_waveform_ncc']}",
    )

    return checks


def main() -> int:
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("results")
    checks = run_checks(target)
    failed = 0
    for name, ok, detail in checks:
        tag = "PASS" if ok else "FAIL"
        if not ok:
            failed += 1
        print(f"[{tag}] {name}: {detail}")
    print(f"\nSummary: {len(checks) - failed}/{len(checks)} passed, {failed} failed.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
