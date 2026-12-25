# Sperm Whale Coda Findings (Independently Re-Verified)

Mostly harmless notes on sperm whale clicks, rhythms, and the surprisingly common ways public bioacoustic datasets can mislead an overeager computer.

This repository publishes only findings that survived fresh, from-scratch re-verification after a strict adversarial audit knocked down several flashier claims. There are no manuscript drafts here. Every finding has clean code, exact aggregate JSON outputs, a verifier that checks the actual scientific assertions, and tamper tests proving the verifier fails when you corrupt the numbers.

## Verified Findings

| # | Finding | Key result |
| --- | --- | --- |
| 1 | [Tempo stretches rhythm unevenly inside a single coda type](findings/01-tempo-rhythm-stretch.md) | Dominica `EC1` `1+1+3` codas: adjacent `r = +0.622` [`+0.417`, `+0.715`] (`Focal`-only `r = +0.613`, shuffle `p = 0.001`). Pacific `PO` "reversal" collapses once centered by coda type. |
| 2 | [Clan-level diversity of Menzerath's law](findings/02-menzerath-by-clan.md) | Across 9 clans (`EC2` Caribbean), 6 (`EC2`, `PALI`, `PO`, `RI`, `SH`, `SI`) sit strictly between the constant-gap and constant-duration nulls. `FP` shows no compression, `EC1` sits near constant duration, and `REG` varies regionally. |
| 3 | [Sympatric timing precision in the Galápagos](findings/03-sympatric-timing-precision.md) | At matched tempo and fine timing resolution, `GAL:REG` is `2.59x` more regular than `GAL:PO` (`1.913%` vs `4.959%`, CI [`2.149`, `3.102`], `p = 0.00025`). |
| 4 | [Near-synchronous coda onsets off Dominica](findings/04-synchronous-onsets.md) | Under a clean primary-tag local jitter null, `S13` exceeds chance on `13/14` dates (`2.16x` all dates, `3.14x` later 7 dates). Negative result in the 2023 birth encounter `S05` (`1.01x`, `p = 0.365`). |
| 5 | [Speaker mixing inflates second-order sequence structure](findings/05-speaker-mixing-illusion.md) | Splitting mixed `S13` streams by annotated whale removes `92.7%` to `94.0%` of second-order predictability gain. Length and sample-size controls rule out a small-sample artifact. Includes an honest alternating-split coarseness control. |
| 6 | [Repeatable pulse-envelope shift inside fast Dominica codas](findings/06-pulse-envelope-shift.md) | Pulse envelopes shift `-6.6 to -9.6 us` in fast codas (`>= 5.5 Hz`), while raw-carrier waveform delay does not shorten (`+1.8 to +2.5 us`). Both methods recover an inserted `-8.0 us` synthetic delay. Cause remains open. |
| 7 | [Zipf slope vs dimensionality, ending negative result, and species separation](findings/07-repertoire-endings-species.md) | `C14` (`r = -0.729` inside `S02`, `-0.842` across 9 clans), `Endings` negative result with an honest small-sample `rem == 0` caveat, and decontaminated `CESCAB` click separation (`69/121` vs `3/15`, Fisher `p = 0.0115`). |
| 8 | [Public sperm whale dataset quality audit](findings/08-dataset-quality-audit.md) | Eight verified defects spanning mixed date formats, cross-file duplication, overlap-slot labels, dual-tag errors, mismatched `48 kHz` clips, missing `mean_pk2` vowel labels, `5 ms` grids, and underwater loudspeaker calibration tones. |

## What Was Excluded

Our adversarial audit rejected every claim that failed fresh verification, depended on reused splits presented as blind holdouts, duplicated the same physical whales across files, relied on broken null models, or tripped on calibration artifacts. Excluded items include:

- Acoustic clang tomography claims contaminated by logged underwater loudspeaker emissions.
- Pneumatic head-shrinkage, `220 ms` sawtooth, or nasal-recharge interpretations of pulse-envelope shifts.
- Chorus refractory laws, `11.8x` or `16x` enrichment ratios, and treating `S05`, `S07`, or `S13` as independent replicates of `S01`.
- Bi-oceanic chirality (`AUC = 1.0`), off-integer rhythm attractors, topological manifold dimension estimates, universal `1/f` exponents, holdout `REG` inversion, `PO` polarity reversal, human-musician timing comparisons, and oscillator claims.
- Unsupervised deinterleaver benchmarks, dual-channel vocal architecture claims, vowel-masking audio audits using the mismatched `48 kHz` stratum, and modal-trimmed `eta^2` or `snr vs p2/p1` statistics on the glider dataset.
- Within-clan isolation by distance (`C11`), which passed on all dates (`34` seasons) but dropped to `p = 0.013` and `20%` seed pass rate on `L1` once five low-correlation days were removed.

## Quickstart

Third-party datasets are not bundled here. Fetch the five small public CSVs directly and inspect `DATA_SOURCES.md` for official links to the larger audio archives:

```bash
python3 scripts/download_data.py --out data
```

Run the independent verification checks on the committed aggregate results, test that the verifier actually catches tampered JSONs, and run the prose linter:

```bash
python3 scripts/verify_results.py results
python3 scripts/tamper_test.py
python3 scripts/lint_prose.py
```

To regenerate all CSV-based JSON outputs from scratch after downloading data (including `S05/Haifa_annotations.csv`):

```bash
python3 scripts/run_all.py --csv-only --data-dir data --out-dir results
```

## Provenance, AI Disclosure, and License

- **Data attribution:** Full citations, DOIs, URLs, checksums, and licensing caveats for every upstream dataset and prior publication are listed in [DATA_SOURCES.md](DATA_SOURCES.md).
- **AI assistance:** AI coding and research agents assisted with literature lookup, forensic review, verification script authoring, and Markdown drafting. Every numerical claim published here was re-run from raw data with fixed hygiene checks, tested against explicit nulls, and checked by tamper-tested assertions.
- **License:** Original code and prose in this repository are released under the [MIT License](LICENSE). That license grants no new rights over third-party datasets.
