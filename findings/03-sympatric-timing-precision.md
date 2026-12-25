# Finding 3: Sympatric Timing Precision in the Galápagos (`REG` vs `PO`)

In the same Galápagos waters, at the same click tempo and timing resolution, regular codas from the `REG` clan keep noticeably tighter timing than regular codas from the `PO` clan.

## Controls applied

Two traps ruin naive timing-precision comparisons in `S02`:

1. **Coarse quantization:** the 1992 and 1993 campaigns were annotated on a `5 ms` grid (Finding 8), which adds artificial jitter to clans sampled heavily in those years (`PO`, `FP`, `SH`). Here we drop every coda lying on a `5 ms` or `12.5 ms` grid.
2. **Tempo mismatch:** faster codas can look tighter on relative metrics than slower ones. Here we restrict both clans to the `10th` to `90th` percentile tempo range of `GAL:PO` mean core inter-click intervals.

Both clans are sampled in the same location (`loc == "GAL"`). We select regular codas having at least four core intervals (excluding the final gap) with `max / min <= 1.45`. We compute the detrended second-difference irregularity metric:

`jitter = 100 * sqrt(mean(dd^2) / 6) / mean(core_ICIs)`

where `dd` is the second difference of consecutive core intervals. Standard coefficient of variation (CV) is reported alongside it as a sanity check. All confidence intervals come from date-clustered bootstrap resampling (`4,000` draws).

## Results

| Subset | Tempo window (ms) | `GAL:REG` jitter [95% CI] | `GAL:PO` jitter [95% CI] | Ratio `PO / REG` [95% CI] | CV ratio `PO / REG` [95% CI] |
| --- | --- | --- | --- | --- | --- |
| Post-cutoff | `124.8` to `277.8` | `1.913%` [`1.682`, `2.203`] (`n = 821`, 16 dates) | `4.959%` [`4.178`, `5.698`] (`n = 145`, 6 dates) | `2.592x` [`2.149`, `3.102`] (`p = 0.00025`) | `2.659x` [`1.990`, `3.081`] |
| All dates | `113.8` to `268.8` | `2.131%` [`1.966`, `2.293`] (`n = 1,731`, 41 dates) | `4.654%` [`4.401`, `5.020`] (`n = 485`, 13 dates) | `2.184x` [`1.994`, `2.448`] (`p = 0.00025`) | `2.525x` [`2.092`, `2.827`] |

Median core tempi match closely: `208.0 ms` (`REG`) versus `204.0 ms` (`PO`) in the post-cutoff sample, and `207.4 ms` versus `200.6 ms` across all dates. Coarse-grid exclusions removed `4` `REG` and `8` `PO` codas post-cutoff (`33` and `66` across all dates).

## What this does not claim

We do not compare sperm whale coda regularity to human musicians, because published human tapping studies report different summary metrics over different task structures. We also make no claim about an internal biological oscillator: second-difference autocorrelation patterns (`-0.667` at lag 1) follow automatically from taking second differences of white timing noise. This result also inherits an obvious scope limit from `S02`: the `REG` clan is named for its regular click spacing (Hersh et al. 2022), so the informative part here is the quantitative gap between two sympatric clans after matching tempo and removing coarse grids.

## Source files

- Module: [f03_sympatric_timing_precision.py](../src/whale_verify/f03_sympatric_timing_precision.py)
- Results: [f03_sympatric_timing_precision.json](../results/f03_sympatric_timing_precision.json)
