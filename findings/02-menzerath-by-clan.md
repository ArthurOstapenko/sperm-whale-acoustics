# Finding 2: Clan-Level Diversity of Menzerath's Law

Menzerath's law predicts that longer sequences use shorter building blocks. Youngblood (2025, *Science Advances*) showed that sperm whale codas follow this broad trend across species archives. What gets lost in a pooled slope is that sperm whale clans do not agree on the slope at all.

## Method and trivial nulls

For all nine clans (`EC1` and `EC2` counted as Caribbean, and the seven `S02` clans in the Pacific), we regressed `log(mean_ICI)` on `log(nClicks)` for codas with 3 to 14 clicks, reporting `b = -slope` so that `b > 0` means compression. We parsed both slash and hyphen dates in `DominicaCodas.csv` and deduplicated `EC1`.

Any real slope needs to be judged against two boring null cases:

1. **Constant-gap null (`b = 0`):** interval length has nothing to do with how many clicks are in the coda.
2. **Constant-duration null (`b_dur ~ 1.19 to 1.28`):** total coda duration is unrelated to click count, so dividing the same total duration by more intervals automatically forces `mean_ICI` downward.

We estimated 95% confidence intervals by resampling whole recording dates, and calculated the constant-duration null by shuffling coda durations across click counts.

## Results across nine clans (post-cutoff split)

| Clan | Ocean | `n` codas | Dates | `b` [95% CI] | Within-date `b` | Constant-duration null | Classification |
| --- | --- | ---: | ---: | --- | ---: | ---: | --- |
| `EC1` | Caribbean | 3,247 | 13 | `+1.203` [`+0.884`, `+1.720`] | `+1.176` | `+1.221` | Near constant duration |
| `EC2` | Caribbean | 560 | 3 | `+0.788` [`+0.449`, `+0.988`] | `+0.760` | `+1.212` | Non-trivial compression |
| `PALI` | Pacific | 1,139 | 8 | `+0.956` [`+0.871`, `+1.013`] | `+0.947` | `+1.230` | Non-trivial compression |
| `RI` | Pacific | 838 | 10 | `+0.857` [`+0.724`, `+1.041`] | `+0.838` | `+1.255` | Non-trivial compression |
| `PO` | Pacific | 773 | 8 | `+0.807` [`+0.659`, `+0.906`] | `+0.757` | `+1.198` | Non-trivial compression |
| `SH` | Pacific | 1,972 | 28 | `+0.571` [`+0.486`, `+0.664`] | `+0.578` | `+1.255` | Non-trivial compression |
| `SI` | Pacific | 621 | 8 | `+0.241` [`+0.119`, `+0.380`] | `+0.250` | `+1.261` | Non-trivial compression |
| `FP` | Pacific | 955 | 14 | `+0.257` [`-0.088`, `+0.548`] | `+0.324` | `+1.257` | Near constant gap |
| `REG` | Pacific | 6,128 | 25 | `-0.187` [`-0.438`, `+0.159`] | `+0.077` | `+1.194` | Regional mix, CI crosses zero |

Every single one of the six non-trivial clans (`EC2`, `PALI`, `RI`, `PO`, `SH`, `SI`) stays strictly between the two trivial nulls on the full all-dates dataset as well. `EC2` has only 3 post-cutoff dates (6 dates overall: `b = +0.708`, CI [`+0.518`, `+0.885`]), so its post-cutoff interval should be read with small-cluster caution.

## Why `REG` is not a clean clan-wide reversal

Earlier internal drafts claimed that `REG` inverted Menzerath's law on the later split. Two problems sink that headline:

1. The pooled post-cutoff confidence interval crosses zero (`-0.187`, CI [`-0.438`, `+0.159`]), and the within-date slope is slightly positive (`+0.077`).
2. `68.0%` of the post-cutoff `REG` rows (`4,183 / 6,148`) come from five days in Northern Chile (2000) and Tonga (2003) whose `within_clan_correlation` column in `S02` sits between `0.065` and `0.160` (Finding 8).

| `REG` subset (post-cutoff) | `n` codas | Dates | `b` [95% CI] | Within-date `b` |
| --- | ---: | ---: | --- | ---: |
| All `REG` | 6,128 | 25 | `-0.187` [`-0.436`, `+0.146`] | `+0.077` |
| `within_clan_correlation >= 0.2` | 1,946 | 20 | `-0.068` [`-0.211`, `+0.088`] | `-0.025` |
| `GAL` only (post-cutoff) | 1,654 | 16 | `-0.121` [`-0.278`, `+0.077`] | `-0.060` |
| `GAL` only (earlier split) | 2,127 | 25 | `-0.106` [`-0.171`, `-0.040`] | `-0.094` |
| `GAL` only (all dates) | 3,781 | 41 | `-0.112` [`-0.191`, `-0.027`] | `-0.081` |
| `CHL_N` | 3,935 | 4 | `+0.126` [`+0.036`, `+0.488`] | `+0.320` |
| `PNG` | 262 | 3 | `+0.277` [`+0.069`, `+0.650`] | `+0.307` |
| `TON` | 247 | 1 | `+0.048` (single date) | `+0.048` |

Galápagos `REG` shows a modest negative slope on the full record (`-0.112`, CI [`-0.191`, `-0.027`]), while the other three regions are positive. Calling that a clan-wide inversion would overstate what the data support.

## Relation to prior work

Menzerath's law in sperm whale codas was already reported by Youngblood (2025). Our contribution here is narrower and more useful: breaking the slope down clan by clan against the constant-gap and constant-duration null models, and separating the regional `REG` pattern from low-correlation days.

## Source files

- Module: [f02_menzerath_by_clan.py](../src/whale_verify/f02_menzerath_by_clan.py)
- Results: [f02_menzerath_by_clan.json](../results/f02_menzerath_by_clan.json)
