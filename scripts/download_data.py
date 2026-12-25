#!/usr/bin/env python3
"""Download directly fetchable public CSVs and verify SHA-256 checksums.

Third-party datasets are not bundled in this repository. Some archives carry
restrictive redistribution licenses or live on multi-GB repositories. This
script downloads the five small public CSV tables directly with checksum
verification and prints official links and checksums for the audio archives.
"""
from __future__ import annotations

import argparse
import hashlib
import sys
import urllib.request
from pathlib import Path

DIRECT_CSV = [
    {
        "id": "S01-DominicaCodas",
        "dest": "S01/DominicaCodas.csv",
        "url": "https://raw.githubusercontent.com/Project-CETI/sw-combinatoriality/7228c8eed2cc27ddd23b74c51aeccec9d762389e/data/DominicaCodas.csv",
        "sha256": "53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45",
    },
    {
        "id": "S01-SWD",
        "dest": "S01/sperm-whale-dialogues.csv",
        "url": "https://raw.githubusercontent.com/Project-CETI/sw-combinatoriality/7228c8eed2cc27ddd23b74c51aeccec9d762389e/data/sperm-whale-dialogues.csv",
        "sha256": "1856c8bf915cc5ae6f928aaa2036cbbc6ad8840bb6e4f6a96aaeb96953215da2",
    },
    {
        "id": "S02-Pacific",
        "dest": "S02/pacific_coda_data.csv",
        "url": "https://osf.io/download/9hwmj/?version=2",
        "sha256": "96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf",
    },
    {
        "id": "S03-Galapagos",
        "dest": "S03/codasp.galapagos.20260423.csv",
        "url": "https://osf.io/download/tgn2u/",
        "sha256": "7836c5e6c051927f2f4ead31414ad3250603664ceaadcb43edde3c5aa34c638d",
    },
    {
        "id": "S13-Assayag",
        "dest": "S-Assayag/dswp-2014-2016-retagged-maor-2025.csv",
        "url": "https://raw.githubusercontent.com/MaorAssayag/coda-sequences-relations-and-prediction/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93/dataset/dswp-2014-2016-retagged-maor-2025.csv",
        "sha256": "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856",
    },
]

MANUAL_SOURCES = [
    ("S05 (Birth encounter CSV, CC BY-NC-ND 4.0)", "https://drive.google.com/file/d/15y5Yt0IKtH9wzFNWkyzNdDUnhp-a62Kn/view", "data/S05/Haifa_annotations.csv", "a5be2fc8c5f35efd3b5f815de7c9fcd4791e1e1e1e7eda8c116e399372f1e5b7"),
    ("S04 (May 2018 60 kHz FLAC + XLS)", "https://drive.google.com/drive/folders/1Q6jTnLI9OhtLmjRDMKodFG4sNUi2bCUE", "data/S04/", "see DATA_SOURCES.md"),
    ("S07 (WhAM DSWP clips, CC BY 4.0)", "https://huggingface.co/datasets/orrp/DSWP", "data/S07/", "see DATA_SOURCES.md"),
    ("S09 (WhaleSonic HDF5, CC BY 4.0)", "https://doi.org/10.3929/ethz-b-000722140", "data/S09/", "see DATA_SOURCES.md"),
    ("S14 (CESCAB 240 kHz glider, CC BY 4.0)", "https://doi.org/10.5281/zenodo.24695393", "data/S14/", "see DATA_SOURCES.md"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("data"))
    ap.add_argument("--check-only", action="store_true")
    args = ap.parse_args()

    failed = 0
    for item in DIRECT_CSV:
        target = args.out / item["dest"]
        if not args.check_only and not target.exists():
            target.parent.mkdir(parents=True, exist_ok=True)
            print(f"Downloading {item['id']} -> {target}")
            urllib.request.urlretrieve(item["url"], str(target))
        if not target.exists():
            print(f"MISSING {item['id']}: {target}")
            failed += 1
            continue
        digest = sha256_file(target)
        if digest != item["sha256"]:
            print(f"CHECKSUM MISMATCH {item['id']}: got {digest}, expected {item['sha256']}")
            failed += 1
        else:
            print(f"OK {item['id']}: {digest}")

    print("\nManual download archives (see DATA_SOURCES.md for full citations):")
    for label, url, dest, digest in MANUAL_SOURCES:
        print(f"  - {label}\n    URL: {url}\n    Save to: {dest}\n    SHA-256: {digest}")

    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
