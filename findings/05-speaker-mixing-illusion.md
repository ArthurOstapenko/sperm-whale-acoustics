# Finding 5: Speaker Mixing Inflates Apparent Second-Order Sequence Structure

When codas from two or more alternating sperm whales are flattened into a single stream, a second-order Markov model suddenly looks clever. Most of that advantage vanishes the moment you split the stream by annotated whale.

## Method

We used deduplicated `S13` records (one primary tag per date, fixed dates) and built two 8-symbol alphabets strictly on the earlier 7 dates (`<= 2015-03-31`):

- `ct8`: top seven `guy_coda_type` labels plus `OTHER`.
- `km8`: 8-cluster k-means fitted on six coda rhythm features.

We measured second-order predictability gain, `G2 = H(M1) - H(M2)` in bits per coda, using hierarchical Dirichlet-backoff smoothing tuned on training dates by leave-one-date-out cross-validation, alongside plain Laplace smoothing (`alpha = 0.5`). We evaluated both the chronological split (later 7 dates) and leave-one-date-out cross-validation across all 14 dates.

## Results

| Alphabet and evaluation | Pooled `G2` (bits) | Single-whale `G2` (bits) [95% CI] | Collapse [95% CI] |
| --- | ---: | --- | --- |
| `ct8`, Dirichlet, later 7 dates | `0.4060` | `0.0298` [`+0.0152`, `+0.0509`] | `92.7%` [`89.6%`, `95.8%`] |
| `ct8`, Laplace, later 7 dates | `0.4820` | `-0.0025` [`-0.0361`, `+0.0350`] | `100.5%` [`93.2%`, `108.8%`] |
| `ct8`, Dirichlet, LODO all 14 dates | `0.2797` | `0.0167` | `94.0%` |
| `km8`, Dirichlet, later 7 dates | `0.2858` | `0.0172` [`-0.0213`, `+0.0556`] | `94.0%` [`82.0%`, `107.8%`] |
| `km8`, Laplace, later 7 dates | `0.4331` | `0.0092` [`-0.0528`, `+0.0718`] | `97.9%` [`81.9%`, `111.0%`] |
| `km8`, Dirichlet, LODO all 14 dates | `0.2595` | `0.0173` | `93.4%` |

Under Dirichlet backoff on `ct8`, a small positive residual remains inside single-whale streams (`+0.0298` bits, 95% CI [`+0.0152`, `+0.0509`]). We report that residual openly rather than pretending it is zero.

## Not a sample-size artifact, and a frank coarseness control

Splitting a bout into separate whale tracks makes streams shorter and reduces the number of training transitions. Two controls rule that out as the cause of the collapse:

- **Chunking pooled streams to match single-whale lengths:** `ct8` retains `0.3733` bits (vs `0.4060` pooled) and `km8` retains `0.2854` bits (vs `0.2858` pooled).
- **Subsampling pooled training size to match single-whale training events (`2,097`):** `ct8` retains `0.3823` bits and `km8` retains `0.2833` bits.

At the same time, it is worth being blunt about how coarse `G2` is on an alternating stream. If you ignore whale labels entirely and simply split every bout into even and odd rows (`alt`), `G2` drops by `94.1%` on `ct8` and `80.0%` on `km8`. Random two-way splits (`rand2`) cut it by `65.9%` and `54.6%`, and permuted labels (`perm`) cut it by `66.6%` and `59.1%`. That confirms the core intuition: when two whales take turns with different repertoires, `coda_{t-2}` predicts `coda_t` largely because it predicts who is talking.

## Relation to prior work

Sharma et al. (2024) already kept speaker identities when modeling coda transitions, so they are not the target of this critique. The practical warning applies mainly to sequence models that pool unlabeled or mixed streams across whales, and to long-context modeling such as WhaleLM (2024) where speaker-change structure interacts with multi-step prediction. Assayag et al. (2026) analyzed sequence relations in this same `S13` corpus.

## Source files

- Module: [f05_speaker_mixing_illusion.py](../src/whale_verify/f05_speaker_mixing_illusion.py)
- Results: [f05_speaker_mixing_illusion.json](../results/f05_speaker_mixing_illusion.json)
