# Finding 8: Public Sperm Whale Dataset Quality Audit

Before drawing cosmic conclusions about whale syntax or nasal physics, it helps to check whether the date parser skipped a fifth of the file or the "whale" is a loudspeaker. Across the public archives we audited, we independently verified eight concrete defects that quietly trip up naive analyses.

## 1. `DominicaCodas.csv` (`S01`): mixed date formats and pre-2011 row sorting

- Out of `8,719` rows, `6,797` store dates as `dd/mm/yyyy` and `1,922` (`22.04%`) store dates as `dd-mm-yyyy`. Our dual-format parser reads all `8,719` rows with `0` date errors.
- A slash-only parser silently drops those `1,922` rows, shrinking post-2011 `EC1` from `3,654` to `1,867` codas (`1,702` of which overlap earlier `S13` dates).
- In 2010 single-whale runs (`673` codas), click counts step up `25` times and down `3` times. Row order before 2011 appears sorted by click count and cannot be treated as recording time.

## 2. Caribbean cross-file overlap and `SWD` alphabetical split

- `3,678 of 3,933` (`93.52%`) `S13` rows appear in `sperm-whale-dialogues.csv` (`SWD`), with the same `Whale` label on `3,676` of them.
- `3,774 of 3,789` (`99.60%`) `DominicaCodas.csv` rows from 2014 onward appear in `S13`.
- Splitting `SWD` alphabetically at `REC >= "sw090b004_27750"` is not chronological because tag IDs encode day-of-year rather than year. `502 of 1,312` (`38.26%`) rows in that late split come from earlier dates, including `415` from 2014.

## 3. `S05` birth encounter: `SegmentWhale` is an overlap-slot counter

- A deterministic rule that assigns the lowest free overlap slot from timestamps alone reproduces **`5,491 of 5,730` (`95.83%`)** `SegmentWhale` labels.
- `1,264 of 1,265` (`99.92%`) codas labeled `SegmentWhale = 2` begin while a coda labeled `1` is still sounding. Do not use `SegmentWhale` as individual whale identity.

## 4. `S13` dual-tag speaker and clock audit

- On codas recorded simultaneously by two clean tag pairs (`342` consecutive shared pairs), annotators agree on same vs different whale **`91.23%`** of the time (Cohen's `kappa = 0.823`).
- However, `51 of 232` (`21.98%`) shared codas labeled `Focal = 1.0` on at least one tag are labeled `Focal = 1.0` on **both** tags, which is physically impossible for a single caller.
- When one tag groups consecutive non-focal codas under a single label, the second tag splits them as different whales in **`70 of 290` (`24.14%`)** cases.
- `sw119a` and `sw119b` share **`80`** duplicate physical codas.
- Tag pair `sw100a/sw100b` fails alignment with **`+3,953.4 ppm`** clock drift, **`517.4 ms`** residual SD, `10.67 ms` median max interval mismatch, and an offset of `-10,088.5 s` against `-2,751.0 s` predicted by `TagOnTime`. Clean pairs show `5 to 10 ppm` drift and `0.13 to 0.18 ms` interval agreement.

## 5. `S07` WhAM clips: 48 kHz mismatch and 120 kHz single-tag origin

- Aligning clip durations against `DominicaCodas.csv` rows plus `1.000 s` matches **`1,313 of 1,365`** clips in row order (`1,259` in consecutive runs).
- Checking whether the actual audio reproduces the catalog click pattern (`>= 80%` of clicks within `4 ms`):

| Stratum | Matched | Total | Rate |
| --- | ---: | ---: | ---: |
| `2ch_120000Hz` (DTAG) | 181 | 200 | `90.5%` |
| `1ch_44100Hz` (mono) | 286 | 348 | `82.2%` |
| `2ch_96000Hz` (stereo) | 22 | 39 | `56.4%` |
| **`2ch_48000Hz` (stereo)** | **22** | **650** | **`3.4%`** |
| Random catalog row control | 58 | 1,253 | `4.6%` |

- In addition, **`85 of 103`** usable `120 kHz` clips match click times from a single `S13` tag (`sw061b`, 2015-03-02) with median worst-click error `0.016 ms` (versus `2 / 103` under a `4 ms` jitter control). Do not treat `S07` as independent from `S01` or `S13`.

## 6. `S03` Galápagos vowel table: `a` coincides with missing `mean_pk2`

| `autovbycoda` | Missing `mean_pk2` | Present `mean_pk2` |
| --- | ---: | ---: |
| `a` | **136** | **0** |
| `i` | 0 | 238 |
| `?` | 0 | 313 |

Every single `a` vowel label (`136 / 136`) coincides with a missing `mean_pk2` value, and zero `i` or `?` labels do.

## 7. `S02` Pacific codas: coarse quantization and low-correlation `REG` days

- Whole 1992 and 1993 campaigns (`BAK`, `KIR`, `PAN`, `TON`, `CHL_N`, `CHL_S`, `EAS`, `ECU`, `NZL_N`, `PER`) have `53.8%` to `100.0%` of codas lying strictly on a `5 ms` grid. By clan, that affects `25.09%` of `FP`, `16.35%` of `PO`, `14.94%` of `SH`, and `8.32%` of `SI` (versus `0.30%` `PALI`, `0.71%` `REG`, and `0.79%` `RI`).
- **`4,183 of 6,148` (`68.04%`)** post-cutoff `REG` rows come from five days with `within_clan_correlation` below `0.20`: Northern Chile `2000-04-09` (`0.1323`, `n = 1,963`), `2000-04-10` (`0.1515`, `n = 629`), `2000-07-21` (`0.1598`, `n = 691`), `2000-11-07` (`0.0647`, `n = 653`), and Tonga `2003-08-09` (`0.1458`, `n = 247`).

## 8. `S09` WhaleSonic: underwater loudspeaker calibration emissions

Two recordings in the WhaleSonic archive (`2023-12-28--17-08-10--01-16-10.hdf5` and `2024-01-12--07-45-06--01-33-37.hdf5`) contain an `/emissions` group logging Lubell LL916 underwater loudspeaker calibration sequences (`3` and `17` emissions, respectively).

| Recording | Logged emissions | Direct pulse NCC (med / max) | Prior detector events in emissions | GONG events in emissions | Matched NCC (med / max) | Max lag (ms) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `2023-12-28` (`Holdout2`) | 3 | `0.625` / `0.964` | `3 / 105` | 1 | `0.962` / `0.964` | `4.2` |
| `2024-01-12` (`Holdout3`) | 17 | `0.831` / `0.895` | `18 / 38` | 16 | `0.855` / `0.974` | `20.7` |

Unmasked calibration emissions mimic narrowband slow clicks (waveform normalized cross-correlation up to **`0.974`**). Any analysis of WhaleSonic recordings should mask `/emissions` windows and consult the recording overview sheet before classifying events as whale vocalizations.

## Source files

- Module: [f08_dataset_quality_audit.py](../src/whale_verify/f08_dataset_quality_audit.py)
- CSV audit results: [f08_csv.json](../results/f08_csv.json)
- `S07` audit results: [f08_s07_audit.json](../results/f08_s07_audit.json)
- `S09` WhaleSonic audit results: [f08_whalesonic_audit.json](../results/f08_whalesonic_audit.json)
