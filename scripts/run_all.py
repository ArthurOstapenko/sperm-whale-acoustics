#!/usr/bin/env python3
"""Run independent re-verification modules and save aggregate JSON results."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from whale_verify.f01_tempo_rhythm_stretch import run_f01
from whale_verify.f02_menzerath_by_clan import run_f02
from whale_verify.f03_sympatric_timing_precision import run_f03
from whale_verify.f04_synchronous_onsets import run_f04
from whale_verify.f05_speaker_mixing_illusion import run_f05
from whale_verify.f06_pulse_envelope_shift import run_f06_csv_part, run_f06_s04, run_f06_s07_120khz
from whale_verify.f07_repertoire_endings_species import (
    run_f07a_zipf_dim,
    run_f07b_endings,
    run_f07c_c59_audio,
    run_f07d_c11_ibd,
)
from whale_verify.f08_dataset_quality_audit import (
    run_f08_csv_part,
    run_f08_s07_audit,
    run_f08_whalesonic_audit,
)
from whale_verify.loaders import (
    deduplicate_dominica_ec1,
    load_s01_dominica,
    load_s02_pacific,
    load_s03_galapagos,
    load_s05_birth,
    load_s13,
    load_swd,
    select_primary_tag_per_date,
)
import numpy as np


def _write_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(f"wrote {path}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--csv-only", action="store_true")
    ap.add_argument("--audio-s04-s07-c59", action="store_true")
    ap.add_argument("--hdf5-whalesonic", action="store_true")
    # Optional explicit paths for remote archive locations
    ap.add_argument("--s04-dir", type=Path)
    ap.add_argument("--s04-manifest", type=Path)
    ap.add_argument("--s07-dir", type=Path)
    ap.add_argument("--s07-coda-table", type=Path)
    ap.add_argument("--s07-raw-clicks", type=Path)
    ap.add_argument("--c55-study", type=Path)
    ap.add_argument("--c59-inputs", type=Path)
    ap.add_argument("--c59-study", type=Path)
    ap.add_argument("--ws-h2", type=Path)
    ap.add_argument("--ws-h3", type=Path)
    ap.add_argument("--c62-summary", type=Path)
    args = ap.parse_args()

    d = args.data_dir
    out = args.out_dir

    if args.csv_only:
        s01_rows, s01_stats = load_s01_dominica(d / "S01" / "DominicaCodas.csv")
        swd_rows = load_swd(d / "S01" / "sperm-whale-dialogues.csv")
        s13_rows = load_s13(d / "S-Assayag" / "dswp-2014-2016-retagged-maor-2025.csv", require_valid_ipi=False)
        s13_rows_ipi = load_s13(d / "S-Assayag" / "dswp-2014-2016-retagged-maor-2025.csv", require_valid_ipi=True)
        s02_rows, s02_stats = load_s02_pacific(d / "S02" / "pacific_coda_data.csv")
        s03_rows = load_s03_galapagos(d / "S03" / "codasp.galapagos.20260423.csv")
        s05_rows = load_s05_birth(d / "S05" / "Haifa_annotations.csv")

        _prim_map, s13_prim = select_primary_tag_per_date(s13_rows)
        ec1_dedup, ec1_meta = deduplicate_dominica_ec1(s01_rows, s13_rows)
        print("loaded:", s01_stats, "ec1_dedup:", ec1_meta, "s02:", s02_stats)

        _write_json(out / "f01_tempo_rhythm_stretch.json", run_f01(ec1_dedup, s13_prim, s02_rows))
        _write_json(out / "f02_menzerath_by_clan.json", run_f02(ec1_dedup, s01_rows, s02_rows))
        _write_json(out / "f03_sympatric_timing_precision.json", run_f03(s02_rows))
        _write_json(out / "f04_synchronous_onsets.json", run_f04(s13_rows_ipi, s05_rows))
        _write_json(out / "f05_speaker_mixing_illusion.json", run_f05(s13_rows_ipi))
        _write_json(out / "f06_s13_table.json", run_f06_csv_part(s13_rows))

        rng = np.random.default_rng(20261225)
        f07 = {
            "finding": "f07_repertoire_endings_species",
            "c14_zipf_vs_dim": run_f07a_zipf_dim(ec1_dedup, s01_rows, s02_rows, rng),
            "endings_negative": run_f07b_endings(s13_rows, swd_rows, rng, s02_rows=s02_rows, s03_rows=s03_rows),
            "c11_ibd_audit": run_f07d_c11_ibd(s02_rows),
        }
        _write_json(out / "f07_csv.json", f07)

        f08 = run_f08_csv_part(s01_rows, s01_stats, swd_rows, s13_rows, s13_rows_ipi, s02_rows, s03_rows, s05_rows)
        f08["deduplication_meta"] = ec1_meta
        _write_json(out / "f08_csv.json", f08)

    if args.audio_s04_s07_c59:
        if args.s04_dir and args.s04_manifest and args.c55_study:
            res_s04 = run_f06_s04(args.s04_dir, args.s04_manifest, args.c55_study)
            _write_json(out / "f06_s04_audio.json", res_s04)
        if args.s07_dir and args.s07_coda_table and args.c55_study:
            res_s07 = run_f06_s07_120khz(args.s07_dir, args.s07_coda_table, args.c55_study)
            _write_json(out / "f06_s07_120khz.json", res_s07)
        if args.s07_raw_clicks and args.s07_coda_table:
            res_s07_aud = run_f08_s07_audit(
                d / "S01" / "DominicaCodas.csv",
                d / "S-Assayag" / "dswp-2014-2016-retagged-maor-2025.csv",
                args.s07_raw_clicks,
                args.s07_coda_table,
            )
            _write_json(out / "f08_s07_audit.json", res_s07_aud)
        if args.c59_inputs and args.c59_study:
            res_c59 = run_f07c_c59_audio(args.c59_inputs, args.c59_study)
            _write_json(out / "f07_c59_audio.json", res_c59)

    if args.hdf5_whalesonic:
        assert args.ws_h2 and args.ws_h3
        res_ws = run_f08_whalesonic_audit(
            {"Holdout2": args.ws_h2, "Holdout3": args.ws_h3},
            args.c62_summary,
        )
        _write_json(out / "f08_whalesonic_audit.json", res_ws)


if __name__ == "__main__":
    main()
