# Finding 6: Repeatable Pulse-Envelope Shift Inside Fast Dominica Codas

Across fast Dominica sperm whale codas (`>= 5.5 Hz`), the measured inter-pulse interval (`IPI`) drops by roughly `6 to 10 us` from the first half of the coda to the second half. That pattern looks tempting if you want a dramatic story about air valves inside the whale's head. Raw waveform alignment spoils the story cleanly: **the pulse envelope shifts, while the raw carrier waveform delay does not shorten.**

## 1. Dominica `S13` table IPIs (whale-level test)

Using focal-only complete codas (`nClicks >= 4`, all IPIs in `[1, 7]` ms), we compared last-half minus first-half IPI drift (`us`) between fast (`>= 5.5 Hz`) and slow (`< 5.5 Hz`) codas, taking the individual whale as the unit of inference:

| Dataset and rate | Codas | Whales (`n >= 5`) | Whales with majority decreasing | Sign-test `p` | Median drift (`us`) | Fraction decreasing |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `S13` all tags, fast (`>= 5.5 Hz`) | 459 | 13 | **`13 / 13`** | `0.00024` | `-8.33` | `73.6%` |
| `S13` primary tag per date, fast | 327 | 11 | **`11 / 11`** | `0.00098` | `-8.33` | `75.5%` |
| `S13` all tags, slow (`< 5.5 Hz`) | 942 | 12 | `6 / 12` | `1.000` | `0.00` | `54.4%` |
| `S13` primary tag per date, slow | 806 | 9 | `5 / 9` | `1.000` | `0.00` | `56.7%` |

Note that the `S13` table gives summary IPI values from an undocumented pipeline, so checking raw audio is mandatory before interpreting what actually moves.

## 2. Independent May 2018 `S04` audio: envelope vs raw-carrier waveform

The May 2018 `S04` dataset (`27` canonical `60 kHz` FLAC and XLS pairs, three tags `sw140a`, `sw140b`, `sw143a`) is genuinely independent of the 2014 to 2016 `S13` deployments. We measured drift side by side using:

- **Hilbert-envelope matched filter (`XC`)** and **direct Hilbert-envelope peak delay (`ENV`)**.
- **Raw-carrier waveform alignment**: aligning every click's `p1` to the coda-average `p1` and `p2` to the coda-average `p2` via 32x FFT-upsampled cross-correlation with four iterative alignment passes (tested at both `+-0.40 ms` and `+-0.25 ms` windows).
- **Synthetic `-8.0 us` control**: inserting a true `-8.0 us` fractional-sample shift into everything after mid-IPI in the second half of every fast coda.

| Subset (`S04`, May 2018) | `n` | `XC` med (`% neg`) | `ENV` med (`% neg`) | Raw waveform `0.40 ms` med (`% neg`) | Raw waveform `0.25 ms` med (`% neg`) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fast codas, all clean | 341 | **`-6.62 us`** (`62.8%`) | **`-7.37 us`** (`61.9%`) | **`+2.13 us`** (`25.5%`) | **`+2.00 us`** (`26.4%`) |
| Synthetic `-8.0 us` shift recovery | 341 | **`-7.98 us`** (`99.4%`) | n/a | **`-7.89 us`** (`95.0%`) | n/a |
| Fast, amplitude-stable (`<= 2 dB`) | 286 | `-6.05 us` (`62.2%`) | `-7.45 us` (`62.6%`) | `+2.00 us` (`25.2%`) | n/a |
| Fast, unclipped only | 180 | `-7.73 us` (`60.0%`) | `-7.83 us` (`60.0%`) | `+2.54 us` (`29.4%`) | n/a |
| Fast, unclipped and `<= 2 dB` | 138 | `-5.95 us` (`59.4%`) | n/a | `+2.30 us` (`30.4%`) | n/a |
| Slow codas control (`< 5.5 Hz`) | 254 | `-0.44 us` (`50.8%`) | `-4.95 us` (`57.1%`) | `+1.40 us` (`32.7%`) | n/a |

Clipping is common in `S04`: **`42.2%`** of all clean codas (`47.2%` of fast codas) contain a clipped click. Even after dropping clipped codas and restricting to amplitude changes `<= 2 dB`, the envelope-vs-carrier split persists. Every single tag shows the same sign split:

| `S04` tag | `n` fast | `XC` med (`% neg`) | `ENV` med (`% neg`) | Raw waveform med (`% neg`) |
| --- | ---: | ---: | ---: | ---: |
| `sw140a` | 36 | `-12.30 us` (`75.0%`) | `-9.48 us` (`63.9%`) | `+1.29 us` (`30.6%`) |
| `sw140b` | 246 | `-4.76 us` (`58.5%`) | `-7.45 us` (`62.6%`) | `+2.61 us` (`24.0%`) |
| `sw143a` | 59 | `-10.21 us` (`72.9%`) | `-4.48 us` (`57.6%`) | `+1.52 us` (`28.8%`) |

Because slow codas also show a small positive raw-waveform shift (`+1.40 us`), we do **not** claim the acoustic path lengthens. What the synthetic control proves is straightforward: if the physical delay had truly shortened by `8 us`, both methods would have moved by `-8 us`. They did not.

## 3. Raw-audio cross-check on `S07` `120 kHz` clips (one `S13` tag, not independent)

We ran the exact same envelope-vs-waveform check on the `71` clean `S07` `120 kHz` holdout clips with click-level timing cached (`34` fast codas). Remember from Finding 8 that these clips come from a single `S13` tag (`sw061b`, 2015-03-02), so this is a raw-audio cross-check of `S13` rather than an independent corpus:

- **Envelope (`XC`):** median **`-9.64 us`** (`25 / 34 = 73.5%` decrease).
- **Raw-carrier waveform (`0.40 ms`):** median **`+1.82 us`** (`12 / 34 = 35.3%` decrease).
- **Synthetic `-8.0 us` shift recovery:** `XC` **`-8.00 us`** (`34 / 34` decrease) and waveform **`-7.90 us`** (`33 / 34` decrease).

## 4. Open physical hypotheses (and what we do not claim)

The repeatable observation is a slight shift in pulse **envelope** shape across fast codas off Dominica. We make zero claim about pneumatic air volume, head shrinkage, or a `220 ms` sawtooth recharge cycle. Three mundane explanations remain open and need direct testing on new unclipped recordings:

1. **Clipping and receiver distortion** (`42.2%` of clean `S04` codas contain clipped clicks, though the shift also appears in the `180` unclipped codas).
2. **Bandwidth or spectral drift** through the coda, which can move a Hilbert envelope peak without shifting the underlying carrier delay.
3. **Slight head rotation or off-axis aspect change.** Using exit geometry from Zimmer et al. (2005), an `8 us` shift requires a head rotation on the order of `0.65` degrees.

## Relation to prior work

Bøttcher et al. (2018, *JASA* 144:365) already measured `~0.2 ms` IPI variation from soft-structure nasal dynamics on Dominica tags (roughly 25x larger than the `6 to 10 us` envelope trend here). Teloni et al. (2007) proposed air redistribution across click trains, and Gubnitsky et al. (2025, source of `S04`) treated coda IPI as stable across clicks.

## Source files

- Module: [f06_pulse_envelope_shift.py](../src/whale_verify/f06_pulse_envelope_shift.py)
- `S13` table results: [f06_s13_table.json](../results/f06_s13_table.json)
- `S04` audio results: [f06_s04_audio.json](../results/f06_s04_audio.json)
- `S07` `120 kHz` cross-check: [f06_s07_120khz.json](../results/f06_s07_120khz.json)
