# Finding 1: Tempo Stretches Rhythm Unevenly Inside a Single Coda Type

When a sperm whale slows down a coda, it does not behave like a tape player running at 0.9x speed. Some gaps stretch far more than others, even inside the same whale, on the same day, and within a single coda type.

## Dominica EC1 `1+1+3` codas

We used deduplicated `DominicaCodas.csv` rows with both slash and hyphen date formats parsed properly. For every five-click `1+1+3` coda, we measured:

- Total tempo: `T = log(ICI1 + ICI2 + ICI3 + ICI4)`
- Early-to-late interval ratio: `R = log((ICI1 + ICI2) / (ICI3 + ICI4))`

If slower renditions stretched every interval proportionally, `R` would stay flat as `T` rises. Instead, `T` and `R` move strongly together after centering inside each `(whale, date)` group.

| Subset | `n` pairs | Dates | Within-coda `r(T_i, R_i)` [95% CI] | Adjacent `r(T_i, R_{i+1})` [95% CI] | Shuffle null mean (`p`) |
| --- | ---: | ---: | --- | --- | --- |
| 2014 to 2016 (time order) | 763 / 748 | 11 | `+0.702` [`+0.466`, `+0.794`] | `+0.622` [`+0.417`, `+0.715`] | `-0.009` (`0.001`) |
| S13 primary tags, `Focal = 1.0` | 693 / 684 | 9 | `+0.692` [`+0.257`, `+0.785`] | `+0.613` [`+0.293`, `+0.705`] | `-0.004` (`0.001`) |
| Full EC1 (2005 to 2016) | 1,330 / 1,279 | 33 | `+0.707` [`+0.602`, `+0.770`] | `+0.534` [`+0.344`, `+0.619`] | `-0.020` (`0.001`) |
| 2010 only (sorted rows caveat) | 164 / 155 | 7 | `+0.459` [`+0.061`, `+0.711`] | `+0.056` [`-0.076`, `+0.242`] | `-0.038` (`0.142`) |

Two checks confirm the signal is real and properly handled. First, the adjacent-coda link holds on `Focal = 1.0` single-whale streams from primary-tag-only S13 deployments (`r = +0.613`, shuffle `p = 0.001`), so speaker mixing cannot explain it. Second, in the 2010 subset where rows were sorted by click count (Finding 8), the within-coda stretch survives (`+0.459`) while the adjacent-coda link vanishes (`+0.056`), exactly as you would expect when row order stops meaning time.

## Pacific within-type stretching

Earlier draft claims suggested that the Pacific `PO` clan reversed stretching direction relative to `GAL:REG`. That contrast turned out to be a mixture of two coda types per length with different baseline tempos. When we center `log(ICI)` inside `(date, coda_type)` instead of `(date)` alone, the apparent `GAL:REG` minus `PO` polarity gap collapses from `+0.955` [`+0.691`, `+1.250`] to `+0.108` [`-0.153`, `+0.450`].

Even so, individual clans still show clear uneven stretching within a single coda type in the post-cutoff split:

| Clan and length | `n` (date and type) | `r_pos` (within date) | `r_pos` (within date and type) | `mid_iv` (within date and type) | Uniform-tempo null `r_pos` |
| --- | ---: | ---: | ---: | ---: | ---: |
| `GAL:REG` 6c | 242 | `-0.939` | `-0.949` | `+0.230` | `-0.975` |
| `GAL:REG` 7c | 290 | `-0.984` | `-0.866` | `+0.208` | `-0.982` |
| `GAL:REG` 8c | 273 | `-0.972` | `-0.974` | `+0.397` | `-0.943` |
| `PALI` 7c | 179 | `-0.889` | `-0.888` | `+0.740` | `-0.871` |
| `RI` 6c | 99 | `+0.836` | `+0.938` | `-0.666` | `-0.257` |
| `PO` 6c (control) | 173 | `+0.699` | `-0.081` | `-0.066` | `+0.861` |
| `PO` 7c (control) | 99 | `+0.929` | `-0.347` | `+0.404` | `+0.978` |

On the full `S02` table (all dates), `RI` 6c shifts from `-0.907` within date to `+0.791` within date and type, again departing sharply from the uniform-tempo null (`-0.985`). We note honestly that the uniform-tempo null already matches the sign of `GAL:REG` and `PALI` in the pooled within-date column, so the strongest unconfounded evidence for uneven stretching comes from the Dominica `1+1+3` adjacent-coda correlation and the `RI` 6c departure from uniform scaling.

## Relation to prior work

Sharma et al. (2024) documented rhythm, tempo, and adjacent-coda duration rubato in Dominica sperm whales, and Cordivari (2026) confirmed within-whale rubato while questioning between-whale duration matching. The finding here is more specific: tempo changes inside a single coda type do not scale every gap equally, and the duration of one `1+1+3` coda predicts the early-to-late interval skew of the next one made by the same whale.

## Source files

- Module: [f01_tempo_rhythm_stretch.py](../src/whale_verify/f01_tempo_rhythm_stretch.py)
- Results: [f01_tempo_rhythm_stretch.json](../results/f01_tempo_rhythm_stretch.json)
