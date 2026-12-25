# Finding 4: Near-Synchronous Coda Onsets Off Dominica (and a Negative Result in 2023)

Different tagged sperm whales off Dominica start codas within `0.25 s` of each other roughly two to four times more often than expected under a local jitter null. We do not see the same effect in the single-day 2023 birth encounter (`S05`).

## Method

Earlier draft analyses inflated this effect to `11.83x` (by dividing against the `1.0 to 2.5 s` trough instead of a calibrated null) and included dual-tag duplicate rows (`sw119a/b`) and a misaligned tag pair with `+3,953 ppm` clock drift (`sw100a/b`, Finding 8). Here we fix all three issues:

1. Keep exactly one primary tag per recording date in `S13` (the tag with the most codas).
2. Inside each bout (gaps `<= 30 s`, length `>= 5`, at least two annotated whales), count cross-whale onset pairs within `<= 0.25 s`.
3. Compare each date against a per-whale local circular jitter null that shifts each whale's timestamps independently by a uniform offset in `[-2, +2]` seconds (`1,000` replicates per date). We repeat with `[-4, +4]` seconds as a sensitivity check.

Because `SegmentWhale` in `S05` is an overlap-slot counter rather than whale identity (Finding 8), we test `S05` using a label-free onset-jitter test and confirm that the exact same label-free test still detects excess synchrony in `S13`.

## Results in Dominica `S13`

Under the `+-2 s` jitter null, observed near-synchronous pairs exceed the null mean on `13 of 14` dates:

- **All 14 dates:** `313` observed versus `145.03` expected, ratio **`2.158x`** (date-clustered 95% CI [`1.900`, `2.874`]).
- **Later 7 dates (2015-04-01 onward):** `78` observed versus `24.82` expected, ratio **`3.143x`** (date-clustered 95% CI [`2.613`, `3.678`]). Per-date ratios span `2.19x` to `4.33x`.
- **Sensitivity (`+-4 s` jitter):** `13 of 14` dates above null, `2.190x` across all dates ([`1.909`, `2.950`]) and `3.208x` across the later 7 dates ([`2.584`, `3.764`]).

| Date | Tag | Split | Observed (`<= 0.25 s`) | Null mean (`+-2 s`) | Ratio | One-sided `p` |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| 2014-04-16 | `sw106a` | earlier | 9 | 3.65 | `2.47x` | `0.045` |
| 2014-04-24 | `sw114b` | earlier | 1 | 1.78 | `0.56x` | `0.756` |
| 2014-04-29 | `sw119a` | earlier | 2 | 1.44 | `1.39x` | `0.426` |
| 2015-03-02 | `sw061b` | earlier | 134 | 73.40 | `1.83x` | `0.001` |
| 2015-03-19 | `sw078a` | earlier | 13 | 10.02 | `1.30x` | `0.227` |
| 2015-03-26 | `sw085a` | earlier | 44 | 18.80 | `2.34x` | `0.001` |
| 2015-03-31 | `sw090a` | earlier | 32 | 11.12 | `2.88x` | `0.002` |
| 2015-04-01 | `sw091b` | later | 14 | 4.72 | `2.96x` | `0.004` |
| 2015-04-07 | `sw097a` | later | 4 | 1.59 | `2.52x` | `0.124` |
| 2015-04-10 | `sw100b` | later | 24 | 7.41 | `3.24x` | `0.001` |
| 2016-04-12 | `sw103a` | later | 8 | 3.65 | `2.19x` | `0.068` |
| 2016-04-24 | `sw115b` | later | 5 | 1.37 | `3.65x` | `0.008` |
| 2016-05-12 | `sw133b` | later | 18 | 4.16 | `4.33x` | `0.002` |
| 2016-05-13 | `sw134a` | later | 5 | 1.91 | `2.61x` | `0.063` |

## Negative result in `S05` (2023 birth encounter)

| Dataset (label-free test) | Bouts | Codas | Jitter window | Observed pairs (`<= 0.25 s`) | Null mean | Ratio | One-sided `p` |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| `S13` (power check) | 93 | 3,119 | `+-2 s` | 313 | 167.81 | `1.865x` | `0.002` |
| `S05` (birth encounter) | 37 | 5,714 | `+-2 s` | 849 | 839.29 | `1.012x` | `0.365` |
| `S05` (birth encounter) | 37 | 5,714 | `+-4 s` | 849 | 906.84 | `0.936x` | `0.978` |

The label-free test sees `S13` cleanly (`1.865x`, `p = 0.002`), yet finds no enrichment at all in `S05`. One plausible reason is context: `S05` captures a single crowded birth encounter with many whales vocalizing at once, rather than ordinary social bouts. Either way, `S05` does not replicate the `S13` synchrony.

## Relation to prior work

Near-synchronous coda production in sperm whales is already well established. Schulz et al. (2008) reported overlapping codas roughly `1.5x` to `2.1x` above chance across two oceans. Cordivari (2026) found elevated overlap (`25.4%` vs `15.6%` to `16.1%` in surrogates) on Dominica data. Assayag et al. (2026) analyzed sequence structure in this exact `S13` table. We do not claim a new discovery, a refractory law, or a `16x` dual-tag effect.

## Source files

- Module: [f04_synchronous_onsets.py](../src/whale_verify/f04_synchronous_onsets.py)
- Results: [f04_synchronous_onsets.json](../results/f04_synchronous_onsets.json)
