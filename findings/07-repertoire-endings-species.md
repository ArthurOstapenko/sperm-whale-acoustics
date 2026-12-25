# Finding 7: Zipf Slope vs Dimensionality, Ending Negative Result, and Species Separation

This note collects three smaller findings that survived fresh re-verification, plus a short record of one optional candidate (`C11`) that did not clear our stability bar.

## 7a. Zipf slope tracks rhythm dimensionality across clans

Using deduplicated Dominica tables (both date formats parsed) and all seven Pacific `S02` clans, we resampled every coda with five or more clicks to four log-interval slots and computed the linear PCA participation ratio (`PR`). We paired `PR` with the Zipf rank-frequency slope `alpha` fitted over each clan's top 25 coda types.

Clans that rely mostly on tempo scaling (low `PR`, high `PC1`) show steeper Zipf slopes dominated by a handful of frequent types. Clans that spread variation across multiple rhythm dimensions (high `PR`) show flatter frequency distributions.

| Scope | Subset | `r(Zipf alpha, PR)` | Exact or permutation one-sided `p` |
| --- | --- | ---: | ---: |
| Pacific `S02` only (`n = 7` clans) | Post-cutoff | `-0.729` | `0.0425` (exact over 5,040 permutations) |
| Pacific `S02` only (`n = 7` clans) | All dates | `-0.717` | `0.0413` (exact over 5,040 permutations) |
| All `9` clans (`EC1`, `EC2`, `S02`) | Post-cutoff | `-0.842` | `0.0046` (10,000 permutations) |
| All `9` clans (`EC1`, `EC2`, `S02`) | All dates | `-0.830` | `0.0036` (10,000 permutations) |

Post-cutoff values span `EC2` (`PR = 1.111`, `alpha = 1.811`), `EC1` (`1.184`, `1.667`), `REG` (`1.375`, `1.433`), `SI` (`1.483`, `1.274`), `PO` (`1.493`, `1.413`), `RI` (`2.313`, `1.405`), `PALI` (`2.334`, `0.950`), `SH` (`2.401`, `0.681`), and `FP` (`2.774`, `0.900`). Because `n = 7` to `9` clans is small, treat this as a descriptive clan-level correlation rather than a universal law.

## 7b. Negative result on coda endings

The `W01` ending rule asks whether a `>= 100 ms` gap after click nine leaves at most two more clicks (`rem <= 2`). On deduplicated primary-tag `S13` records:

- **No excess short restarts:** `0 of 62` triggered endings with an observable same-whale follow-up restarted within `1.0 s` (median pause `3.025 s`).
- **No prior-gap or duration context effect (`n = 69` with prior coda `<= 30 s`):** previous gap vs `rem` (`r = -0.046`, `p = 0.715`), previous gap vs `stop_now` (`r = +0.053`, `p = 0.670`), previous duration vs `rem` (`r = -0.072`, `p = 0.503`), and same-whale predecessor vs `hit_le2` (`r = +0.084`, `p = 0.661`, date-cluster diff `+0.052`, 95% CI [`-0.046`, `+0.278`]).
- **No cross-ocean deceleration-stop transfer:** a logistic model using pace, previous gap, and trigger gap (`B2`, trained on `212` Dominica and early Pacific codas) scored worse Brier error than a constant base-rate baseline (`B0`) on both the Pacific holdout (`n = 135`: `B2 = 0.2458`, `B1 = 0.2319`, `B0 = 0.2427`) and Galápagos `S03` (`n = 13`: `B2 = 0.2654`, `B1 = 0.2589`, `B0 = 0.2376`).

**Honest caveat:** for the narrower outcome `stop_now` (`rem == 0`) alone, codas preceded by the same whale stopped immediately more often (`r = +0.333`, `p = 0.011`, `n = 69`, date-cluster diff `+0.268`, 95% CI [`+0.151`, `+0.952`]). Three of the five informative dates have only a single same-whale event (`n1 = 1`), so this is noisy and exploratory, though it prevents claiming zero context sensitivity for `rem == 0`.

Also note a dataset caveat: comparing `sperm-whale-dialogues.csv` (`SWD`) with `S13` shows `2,723 of 2,738` matched codas (`99.45%`) carry bit-identical inter-click intervals. Those two files are not independent reannotations.

## 7c. Sperm whale vs dolphin click separation (`S14`, 240 kHz glider)

From the Western Mediterranean `CESCAB` glider archive (Zenodo 24695393, `200` raw clips: `160` sperm whale, `40` dolphin controls), we programmatically removed:

- **3 contaminated dolphin controls** whose time spans overlap a sperm whale annotation in the table (selections `164`, `305`, `1063`).
- **13 overlapping duplicate sperm whale clips** (`>= 50%` overlap of the shorter clip: selections `169`, `239`, `241`, `258`, `342`, `387`, `388`, `389`, `692`, `712`, `1032`, `1068`, `1125`).

On the remaining clean clips with at least 10 high-SNR (`>= 15 dB`) clicks, we tested whether at least 8 clicks and `35%` of clicks fell within `+-0.25 ms` of a single modal inter-pulse interval in `2.0 to 8.5 ms`:

- **Sperm whales:** `69 / 121` (`57.0%`) passed, spanning `25` distinct encounters (10-minute gap rule).
- **Dolphin controls:** `3 / 15` (`20.0%`) passed.
- **Two-sided Fisher's exact test:** odds ratio **`5.308`**, **`p = 0.0115`**.

Earlier modal-trim variance (`eta^2 = 0.98`) and `snr vs p2/p1` claims from this dataset are strictly excluded because both pass on placebos and uniform random numbers.

## Dropped candidate: within-clan isolation by distance (`C11`)

We also re-tested `C11` (within-clan spatial isolation by distance across `S02` Pacific dates) using field-season clusters (`(clan, loc, year)`) and 20 random seeds. On all post-cutoff dates (`34` seasons), both rhythm `L1` and coda-type `JSD` passed (`p = 0.0015` and `0.0005`, `20/20` seeds). Once we removed the five anomalous low-`within_clan_correlation` days (`29` seasons remaining), `L1` slipped to `p = 0.013` and only `4 of 20` seeds (`20%`) passed the strict `p < 0.01` bar on both metrics. Because it failed our pre-set stability rule, `C11` is dropped from the verified findings list.

## Source files

- Module: [f07_repertoire_endings_species.py](../src/whale_verify/f07_repertoire_endings_species.py)
- CSV results: [f07_csv.json](../results/f07_csv.json)
- Glider audio results: [f07_c59_audio.json](../results/f07_c59_audio.json)
