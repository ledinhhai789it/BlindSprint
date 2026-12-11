# BlindSprint: research code for B-SPRINT, S-SPRINT and MBTS

Measurement code for the paper on a message-blind threshold signature with batched
preprocessing (MBTS). It is a research prototype and must not be used in production.
Every number and chart in the "Performance evaluation" section of the paper comes from the
CSV files in `results/`, produced by this code.

This document has two purposes: (1) to let the reader understand the proposed algorithm well
enough to read the code; (2) to describe **exactly which data is used to test and measure**,
what is measured, how to read the results, and how far the results allow a conclusion.

---

## 1. The proposed algorithm on one page

### 1.1 Three layers of construction

| Layer | What it is | In the code |
|---|---|---|
| **B-SPRINT** | Schnorr blind signature for a **single** signer. The signer commits to `(R, B)` first, the requester blinds, the signer returns `(tau, y, z')`, the requester unblinds. | `mbts::bsprint` |
| **S-SPRINT** | Threshold interface for **one slot**: a committee of `n` members plays the signer of B-SPRINT. | `mbts` with `a = 1` |
| **MBTS** | Threshold scheme per **lot**: preprocessing once generates many slots in advance; each row of the lot signs `a` signatures at once thanks to packing (SPRINT-style packed secret sharing). | `mbts` |

The reduction chain of the paper is MBTS → S-SPRINT → B-SPRINT → OMDL.

### 1.2 Parameters `(n, t, a)` and derived quantities

`Params::new(n, t, a)` (`src/mbts.rs`) requires `n >= 3t + 2a - 1` and aborts otherwise.

| Symbol | Formula | Meaning |
|---|---|---|
| `n` | | number of committee members |
| `t` | | maximum number of corrupt members |
| `a` | | packing factor: number of signatures signed together in one row |
| `d'` (`dp`) | `t + 2a - 2` | degree of the response-share polynomial; `d'+1` shares are needed to interpolate |
| `QUAL` (`qual`) | `n - t` | number of qualified dealers |
| `b` | `n - 2t` | number of rows of a lot |
| slots / signatures per lot | `a * b` | |

### 1.3 Preprocessing (done once per lot)

Each step is measured separately in `ops` (the `pre_*` columns):

1. `deal`: each dealer samples 5 polynomials of degree `d'`, `(h, uh, t, w, u)`, publishes the
   coefficient commitments `E_h = g2·h + g4·uh` and `E_tw = g2·t + g3·w + g4·u`, then sends
   shares to the `n` members.
2. `check_dealings`: member `j` checks the shares of **every** qualified dealer with **one**
   multi-scalar multiplication (MSM) using random coefficients.
3. `mix_shares`: compute `lot_digest` (a hash of `sid`, QUAL and all coefficient commitments) and
   mix the shares with the Vandermonde matrix of the SPRINT framework to obtain `b` rows.
4. `publish_points`: the member publishes the points `P = h·G`, `Q = t·G + w·H` for each row,
   with one Fiat–Shamir proof **batched over the whole lot** (the seed hashes the digest, `j` and
   all points, so it is strong Fiat–Shamir) and an identity signature.
5. `verify_points`: batch-check many point messages with one MSM. Soundness error 1/p.
6. `derive_lot`: build the lot `nonce[u][v] = (R_bar, B)` from at least `d'+1` valid messages, by
   interpolation in the exponent. There is a fast path using finite differences when the indices
   are consecutive.

The **"t silent"** variant measures the worst case: `t` members send no points, so steps 5 and 6
run on `n - t` messages and the finite-difference path cannot be used.

### 1.4 Signing one row `u` (for `a` slots)

1. `blind` (requester, per signature): pick `alpha, beta, kappa`, compute
   `R* = kappa·G + alpha·beta^-1·R_bar + alpha·B`, `e = H(S, R*, m)`, send `e* = beta·e`.
2. `member_open`: the member opens `(chi, omega)` for row `u`, with an identity signature.
3. `member_respond`: the member recovers `y` from `d'+1` valid opening shares and returns one
   response share `pi = h_j + Z(j)·sigma_j` **for all `a` slots** (this is where packing saves work).
4. `combine_row` (combiner): interpolate `z'_v`, check with one MSM on `a+2` points. If some share
   is wrong, check shares one by one, exclude and record the wrong ones. Then each requester
   unblinds to obtain the signature `(R*, z, y)`.
5. `verify`: `y != 0` and `z·G + y·H = R* + e·y·S`.

The `judge` procedure traces three kinds of faults publicly: a wrong opening share, a wrong
challenge vector, and a wrong response.

### 1.5 What the paper does **not** claim

Keep the paper's limits in mind when reading the results below:

* Blindness of S-SPRINT and MBTS is only **issuance content blindness**, with no unlinkability after
  publication (because `R*` appears in both the request and the final signature).
* The perfect blindness proof of B-SPRINT does not carry over to the threshold layers; only
  correctness and OMUF carry over.
* Security assumes **sequential** issuance. Arbitrary or batch concurrency is not proved.
* The measurements are **preliminary** and cover computation time only.

---

## 2. Layout

| Path | Contents |
|---|---|
| `src/mbts.rs` | B-SPRINT (`mbts::bsprint`), MBTS (S-SPRINT is the case `a = 1`), the non-blind packed baselines (`baseline`: `sprint`, `sprint_opt`), the work of one Snowblind signer (`snowblind`), tracing, unit tests |
| `src/bls_blind.rs` | Threshold blind BLS baseline on BLS12-381 (one test) |
| `src/bin/mbts_eval.rs` | Benchmark program with three modes: `ops`, `e2e` (all three sets) and `e2e_large` (only `(64,15,10)` and `(128,31,17)`, 7 runs each) |
| `scripts/make_tables.py` | Builds the LaTeX table rows from the CSV files |
| `scripts/make_figures.py` | Prints the bar coordinates of the three charts (signing, preprocessing, throughput) from the CSV files |
| `results/` | Raw measurements (`ops.csv`, `e2e.csv`, `e2e_large.csv`) and the logs of the runs that produced them |

## 3. Requirements and how to reproduce

Rust 1.94 (the recorded results used `rustc 1.94.1`, `x86_64-pc-windows-msvc`), Python 3 for the
scripts. MBTS and the non-blind baselines use Ed25519 (arkworks 0.4); the BLS baseline uses
BLS12-381. Everything runs on **one thread, in one process, with no network**. The recorded results
were taken on an Intel Core i5-10400 (2.90 GHz) under Windows 11.

```powershell
cargo test --release --lib -- mbts bls_blind                  # correctness tests (section 7)
cargo run --release --bin mbts_eval -- ops results/ops.csv    # per-operation timings
cargo run --release --bin mbts_eval -- e2e results/e2e.csv    # end-to-end throughput
cargo run --release --bin mbts_eval -- e2e_large results/e2e_large.csv  # the two larger sets only
python scripts/make_figures.py                                # chart coordinates
python scripts/make_tables.py                                 # table rows
python scripts/make_tables.py --patch path/to/paper.tex       # overwrite table bodies in a .tex
```

A full `ops` run takes tens of minutes; `e2e` at `(128,31,17)` takes minutes per MBTS trial.
Machine, compiler version and date of a run are **not** written into the CSV: record them next to
any new result before publishing it.

---

## 4. The data used to measure: there is no external dataset

All data is **generated randomly inside the program** from fresh keys and the fixed parameters
below. There is no input data file. So the "test data" here consists of: *parameter sets*, *randomly
generated keys and commitments*, *fixed messages*, and *fault scenarios*.

### 4.1 The three main parameter sets

| Label (charts) | `(n, t, a)` | `b = n-2t` | `QUAL = n-t` | `d' = t+2a-2` | Slots per lot `a·b` | Constraint `3t+2a-1 <= n` |
|---|---|---|---|---|---|---|
| A | (32, 9, 3) | 14 | 23 | 13 | 42 | 32 <= 32 (tight) |
| B | (64, 15, 10) | 34 | 49 | 33 | 340 | 64 <= 64 (tight) |
| C | (128, 31, 17) | 66 | 97 | 63 | 1122 | 126 <= 128 |

The first two sets are **tight** against the constraint `n >= 3t + 2a - 1`, meaning `a` is the
largest value the threshold still allows.

### 4.2 Number of repetitions (sample size of the median)

| Group of measurements | Samples (A / B / C) | Note |
|---|---|---|
| Each preprocessing step `pre_*` | 30 / 21 / 11 | 2 warm-up runs are discarded (WARMUP) |
| `pre_derive_lot_t_silent` | 7 / 7 / 7 | Slow, so limited to 7 samples |
| Signing, verification, `id_sign`, `id_verify`, BLS | 100 | `SIGN_SAMPLES` |
| Packing-factor sweep `sweep_pre_total` | 3 | Only 3 samples: the confidence interval is **not** reliable |
| Fault sweep `fault_combine_*` | 50 | `SIGN_SAMPLES / 2` |
| `ssprint pre_total` | 7 | |
| `e2e` per configuration | 20 / 11 / 7 runs | Each run = one complete lot |

Measurements recorded with `samples = 1` (for example `pre_total_of_medians`,
`sign_member_per_sig`, every `bytes_*` row) are **derived quantities** (a sum of medians, a
division by `a`, or computed from encoding lengths), not the median of measured samples. Their
confidence interval degenerates to the value itself.

### 4.3 Data generated in each measurement

| Component | Value used |
|---|---|
| Committee key | `dkg(&p)`: each qualified dealer shares a constant polynomial; produces `S`, `S_j`, `sigma_j`; each member has a random Schnorr identity key (`IdKey::gen`) |
| Dealers | random `deal()`; each lot has `QUAL = n - t` dealers |
| Measured member | `me = 1` (member number 1) |
| Row measured when signing | `u = 0` |
| Session id `sid` | `b"bench-lot"`, `b"sweep-lot"`, `b"fault-lot"`, `b"ssprint-lot"`, `b"sb-session"`; in `e2e`: `"e2e-<i>"` |
| Message | `"measurement message"` (signing/verification), `"sweep"` (sweep of `a`), `"fault"` (fault sweep), `"m<u>-<v>"` (e2e, a different message per slot), `"m<i>"` (Snowblind and BLS in e2e) |
| Random seeds | Every run draws fresh randomness; results are not reproducible bit for bit, only statistically |

### 4.4 The "t silent members" scenario

To measure the worst case of preprocessing, `t` members send no points. They are **spread evenly**:
the members with `j mod step = 0` and `j / step <= t`, where `step = n / t`, are dropped (A: 3, 6, ..., 27;
and so on), so that no run of `d'+1` consecutive indices remains and the fast finite-difference path
cannot be used. The code asserts that exactly `n - t` messages remain (`assert_eq!(part.len(), n - t)`).

### 4.5 Sweep of the packing factor `a` (fixed `n = 64`, `t = 10`)

`b = n - 2t = 44`. The sweep is `a ∈ {1, 2, 4, 8, 12, 16}`, giving `a·b` = 44, 88, 176, 352, 528, 704 slots.
The constraint `3t + 2a - 1 = 29 + 2a <= 64` holds for every `a` up to 16 (`a = 16` gives 61).
Purpose: isolate the effect of packing with `n`, `t` unchanged.

### 4.6 Fault sweep (fixed `(64, 15, 10)`)

The first `f` members send a **wrong response** (`pi + 1`, with the identity signature still valid on
the wrong value), with `f ∈ {0, 1, t/3, 2t/3, t} = {0, 1, 5, 10, 15}`. The code asserts that every run
still produces all `a` signatures and that the excluded list has exactly `f` entries. The measured
time is `combine_row` of one row.

### 4.7 Measurement conventions

* Unit in `ops.csv`: **microseconds (µs)** for times, **bytes** for `bytes_*`.
* Only the measured section is timed; the data of the other members is prepared off the clock.
* Measuring "one member" means the work of member number 1, not of the whole committee.
* `sign_member_per_sig = (sign_open_per_row + sign_respond_per_row) / a`.
* `sign_combine_per_sig = sign_combine_per_row / a`.
* The `snowblind` baseline: the work of **one** signer for **one** signature (three rounds, `t+1` signers per signature). There is no lot to divide by.
* `bytes_*` are computed from compressed encoding lengths (scalar 32 B, point 32 B), **not** measured on a wire.

---

## 5. Baselines used for comparison

| `scheme` | What it is | Why it is there |
|---|---|---|
| `mbts` | MBTS (blind, batched) | The proposal |
| `sprint` | Packed Schnorr SPRINT, **non-blind** | Base cost: how much blindness adds |
| `sprint_opt` | Like `sprint` but with the same optimisations as MBTS (point publication, batch checks, finite differences) | **The baseline in the paper**, a fairer comparison than `sprint` |
| `snowblind` | The work of one Snowblind signer, `f(c,y) = c·y` | An existing concurrent-secure threshold blind signature, on the same group library |
| `bls` | Threshold blind BLS on BLS12-381 | Pairing-based baseline |
| `bsprint`, `ssprint` | Single-signer B-SPRINT and the `a = 1` case | Cost of the two lower layers |

---

## 6. Recorded results and how to read them

Every number comes from `results/ops.csv` and `results/e2e.csv` (medians). The ratio columns are
computed by this README from those same numbers.

### 6.1 Signing, per signature (µs)

Member (`sign_member_per_sig`):

| `(n,t,a)` | MBTS | Non-blind SPRINT | Snowblind | BLS | Snowblind / MBTS |
|---|---|---|---|---|---|
| (32, 9, 3) | 276.1 | 0.6 | 1558.5 | 247.1 | 5.6x |
| (64, 15, 10) | 106.7 | 0.6 | 2725.7 | 240.7 | 25.5x |
| (128, 31, 17) | 82.0 | 0.7 | 3577.2 | 250.2 | 43.6x |

Combiner (`sign_combine_per_sig`):

| `(n,t,a)` | MBTS | Non-blind SPRINT | BLS | BLS / MBTS |
|---|---|---|---|---|
| (32, 9, 3) | 799.1 | 199.7 | 6191.8 | 7.7x |
| (64, 15, 10) | 571.6 | 82.4 | 7626.1 | 13.3x |
| (128, 31, 17) | 524.5 | 67.9 | 11542.8 | 22.0x |

How to read it: the cost of an MBTS member **falls** as `a` grows (packing spreads one row over `a`
signatures), while Snowblind grows with `t` because each signature needs `t+1` signers. In return MBTS
is always slower than non-blind SPRINT because of the extra opening and unblinding steps: this is the
price of blindness.

Request and verification (µs, almost independent of `n`):

| Operation | MBTS | SPRINT | BLS |
|---|---|---|---|
| `sign_request_per_sig` (requester) | ~307 – 316 | ~7.8 | ~344 – 352 |
| `verify` | 284 – 296 | 187 – 197 | ~1880 |

An MBTS signature (96 B) verifies about 6.4 – 6.6 times faster than BLS but about 1.5 times slower than
plain Schnorr.

### 6.2 Preprocessing, one member, one lot (ms)

By step (median, ms):

| Step | A (32,9,3) | B (64,15,10) | C (128,31,17) |
|---|---|---|---|
| `pre_deal` | 6.8 | 16.8 | 31.8 |
| `pre_check_dealings` | 11.4 | 44.3 | 119.9 |
| `pre_mix_shares` | 0.4 | 1.9 | 6.6 |
| `pre_publish_points` | 5.1 | 11.0 | 19.6 |
| `pre_verify_points` | 29.6 | 112.7 | 382.8 |
| `pre_derive_lot` | 1.2 | 19.2 | 126.9 |
| **Total (all n)** | **54.5** | **205.9** | **687.6** |
| `pre_verify_points_t_silent` | 25.2 | 97.3 | 322.0 |
| `pre_derive_lot_t_silent` | 57.9 | 1303.6 | 4920.3 |
| **Total (t silent)** | **106.9** | **1475.0** | **5420.2** |

Per slot (µs) = total / `(a·b)`:

| Configuration | MBTS, all `n` | MBTS, `t` silent | `sprint_opt` | MBTS / `sprint_opt` (all n) |
|---|---|---|---|---|
| A (42 slots) | 1296.7 | 2545.0 | 594.1 | 2.2x |
| B (340 slots) | 605.6 | 4338.2 | 293.1 | 2.1x |
| C (1122 slots) | 612.9 | 4830.7 | 291.6 | 2.1x |

How to read it: with all `n` members present, MBTS preprocessing costs about **twice** non-blind
SPRINT per slot (the cost of blinding). When `t` members are silent, `derive_lot` switches to full
interpolation and becomes the bottleneck: it jumps from 19 ms to 1304 ms at B and from 127 ms to
4920 ms at C. This is a limitation to state plainly; do not present only the all-`n` case.

### 6.3 Sweep of the packing factor `a` (n = 64, t = 10), µs

| `a` | Slots per lot | Preprocessing / slot: MBTS | Preprocessing / slot: `sprint_opt` | Member / signature: MBTS | Combiner / signature: MBTS | Snowblind / signature |
|---|---|---|---|---|---|---|
| 1 | 44 | 3200.5 | 1572.7 | 769.9 | 1484.6 | 1617.3 |
| 2 | 88 | 1637.3 | 810.0 | 393.9 | 966.6 | 1616.9 |
| 4 | 176 | 901.1 | 434.9 | 207.1 | 693.5 | 1581.6 |
| 8 | 352 | 562.8 | 266.2 | 122.3 | 580.6 | 1615.8 |
| 12 | 528 | 429.1 | 204.1 | 91.0 | 532.9 | 1576.5 |
| 16 | 704 | 367.8 | 183.9 | 82.7 | 521.5 | 1701.9 |

How to read it: raising `a` from 1 to 16 cuts the MBTS member cost by about **9.3 times** (769.9 → 82.7)
and the preprocessing cost per slot by about 8.7 times, while Snowblind stays **flat** (~1600) because it
does not benefit from packing. Note that `sweep_pre_total` has only 3 samples.

### 6.4 Cost with wrong responses (64, 15, 10)

| Number of wrong responses `f` | 0 | 1 | 5 | 10 | 15 |
|---|---|---|---|---|---|
| `combine_row`, one row (µs) | 5601.5 | 21805.4 | 30176.2 | 40744.8 | 51227.1 |

A single wrong response already loses the fast path (the batch check fails), so the combiner switches
to checking shares one by one: the cost jumps about 3.9 times from `f = 0` to `f = 1`, then grows
almost linearly in `f` (about 2 ms per additional wrong response). Every wrong response is traced
correctly and honest members are not accused (test `faults_are_traced_and_honest_members_are_not_framed`).

### 6.5 Sizes (bytes, computed from encodings)

| Quantity | A | B | C |
|---|---|---|---|
| MBTS signature | 96 | 96 | 96 |
| Online per signature, without identity signatures | 32.0 | 9.6 | 5.6 |
| Online per signature, with identity signatures | 74.7 | 22.4 | 13.2 |
| Preprocessing points per member | 1248 | 2528 | 4576 |
| Dealer commitments | 896 | 2176 | 4096 |
| (Non-blind SPRINT, online per signature) | 10.7 | 3.2 | 1.9 |

Online bandwidth per signature falls with `a`, while preprocessing cost grows with `n`.

### 6.6 B-SPRINT and S-SPRINT (µs)

B-SPRINT (single signer): `commit` 282.4, `blind` 299.2, `respond` 0.1, `unblind` 380.7, `verify` 275.0.
The signer costs only about 0.1 µs; the whole burden is on the requester side.

S-SPRINT (`a = 1`):

| `(n,t)` | `pre_total` (ms) | `pre_per_slot` (µs) | `open` | `respond` | `combine_unblind` | `verify` |
|---|---|---|---|---|---|---|
| (32, 9) | 45.6 | 3254.7 | 104.3 | 636.6 | 1463.4 | 289.8 |
| (64, 15) | 134.4 | 3953.8 | 107.2 | 656.0 | 1475.7 | 286.1 |
| (128, 31) | 436.9 | 6620.3 | 107.8 | 673.8 | 1516.2 | 277.6 |

How to read it: without packing (`a = 1`) preprocessing per slot is much more expensive than MBTS at
the same `n` (for example at `n = 128`: 6620 µs against 613 µs): the benefit of MBTS comes from packing
per lot.

### 6.7 End-to-end throughput (signatures per second)

`(32, 9, 3)`: 20 runs per scheme (`results/e2e.csv`). `(64, 15, 10)` and `(128, 31, 17)`: 7 runs per
scheme (`results/e2e_large.csv`, run of 2026-12-10 on the machine of section 3; the machine was shared
with other work during that run, so the spread is wide, e.g. MBTS `[13.7, 19.7]` and BLS `[16.7, 32.4]`
at `(64,15,10)`).

| Config | Scheme | Preprocessing (s) | Online (ms) | Total (s) | Throughput |
|---|---|---|---|---|---|
| (32,9,3) | MBTS | 1.7 | 426.0 | 2.1 | **19.8** |
| | `sprint_opt` | 0.8 | 18.2 | 0.8 | 51.6 |
| | Snowblind | 0.0 | 528.9 | 0.5 | 60.5 |
| | BLS | 0.0 | 348.6 | 0.3 | 91.8 |
| (64,15,10) | MBTS | 14.9 | 3266.5 | 18.0 | **18.9** |
| | `sprint_opt` | 9.6 | 185.2 | 9.9 | 34.4 |
| | Snowblind | 0.0 | 2203.0 | 2.2 | 14.5 |
| | BLS | 0.0 | 1380.4 | 1.4 | 23.2 |
| (128,31,17) | MBTS | 109.2 | 14940.4 | 123.7 | **9.1** |
| | `sprint_opt` | 49.9 | 445.7 | 50.3 | 22.3 |
| | Snowblind | 0.0 | 4598.5 | 4.6 | 7.0 |
| | BLS | 0.0 | 761.6 | 0.8 | 42.0 |

How to read it, plainly: MBTS is below the non-blind baseline and below threshold blind BLS in all
three configurations, and above Snowblind only in the two larger ones (about 1.3x). The end-to-end
clock adds the work of **all** members on one core (preprocessing is done by the `n` members one after
another), so it does not reflect the real time of a committee running in parallel; preprocessing
dominates MBTS. The online phase of MBTS alone gives about 99, 104 and 75 signatures per second.
For Snowblind and BLS each run produces `n` independent signatures; for MBTS and `sprint_opt` each run
produces `a·b` signatures (42, 340, 1122).

---|---|---|---|---|
| MBTS | 1.7 | 426.0 | 2.1 | **19.8** |
| `sprint_opt` | 0.8 | 18.2 | 0.8 | 51.6 |
| Snowblind | 0.0 | 528.9 | 0.5 | 60.5 |
| BLS | 0.0 | 348.6 | 0.3 | 91.8 |

How to read it, plainly: in this small configuration MBTS is **not** the fastest in end-to-end
throughput. The main reason is that the end-to-end clock adds the work of **all** members on one core
(preprocessing is done by the `n` members one after another), so it does not reflect the real time of
a committee running in parallel. These numbers are therefore **not enough** to conclude anything about
throughput at larger scale; the per-operation comparisons in sections 6.1 – 6.3 are more trustworthy.
For Snowblind and BLS each run produces 32 independent signatures; for MBTS and `sprint_opt` each run
produces `a·b` signatures (42 at A).

---

## 7. Correctness tests

`cargo test --release --lib -- mbts bls_blind` runs 12 tests. The data is generated inside the tests from
fresh keys and **small** parameter sets (different from the measured ones):

| Test | Parameters | What it checks |
|---|---|---|
| `preprocessing_is_consistent` | (8, 2, 1) | Shares of the dealers give consistent slots; every set of `d'+1` messages gives the same lot |
| `point_message_needs_the_senders_signature` | (10, 2, 2) | A point message without the sender's correct signature is rejected |
| `wrong_points_and_bad_dealing_are_rejected` | (10, 2, 2) | Wrong points and a bad dealing are caught; `find_bad_points` returns the exact index |
| `sign_and_verify_every_slot` | see the test code | Every slot of a lot yields a valid signature |
| `faults_are_traced_and_honest_members_are_not_framed` | (16, 3, 4) | Three kinds of faults (wrong opening share, wrong response, wrong vector) are traced; members 4..n are not accused; one member's evidence cannot be used against another |
| `lot_does_not_depend_on_the_subset` | (16, 3, 4) | The lot is the same for every silent set: `{1,2,3}`, `{14,15,16}`, `{2,7,12}`, `{1,9,16}` (start, end, scattered) |
| `late_dealing_cannot_make_false_points_pass` | | Regression for the weak Fiat–Shamir bug: choosing wrong points, asking for `zeta`, then choosing the final dealing is still caught |
| `baseline_optimised_matches_sprint_style` | | The optimised baseline agrees with the plain one |
| `baseline_sprint_signs` | | The baseline signs and verifies |
| `bsprint_signs_and_rejects_bad_response` | | B-SPRINT signs and rejects a bad response |
| `ssprint_is_the_a_equals_one_case` | | S-SPRINT equals MBTS with `a = 1` |
| `signs_and_verifies` (`bls_blind`) | | Threshold blind BLS signs and verifies |

In addition, the measurement program has **automatic checks while it runs**: `assert!` statements check
`check_dealings` and `verify_points_batch`, that `combine_row` excludes nobody when there is no fault,
that every signature produced passes `verify`, and, in `e2e`, that the number of valid signatures equals
exactly the expected number (`a·b` or 32). If a signature is wrong the program stops and no number is
written.

---

## 8. Reading the CSV

`ops.csv`: `scheme,n,t,a,b,metric,median_us,p95_us,samples,ci_lo,ci_hi`.
`e2e.csv`: columns `median`, `p95` in the unit named by the metric (`_s`, `_ms`, `_sig_per_s`).
`[ci_lo, ci_hi]` is a distribution-free confidence interval of the median from order statistics, at
least 95% when the sample is large enough (**not** valid for the 3-sample and 7-sample metrics).

Main metrics:
`pre_*` (preprocessing steps, µs per lot for one member), `sign_*_per_row` and `sign_*_per_sig` (signing),
`verify`, `id_sign`/`id_verify` (identity signature), `bytes_*`, `sweep_*` (sweep of `a`),
`fault_combine_per_row_f<k>` (k wrong responses), `e2e_*` (throughput = accepted signatures / elapsed time).

Which metric each chart uses:

| Chart | CSV metric |
|---|---|
| Signing, member | `sign_member_per_sig` |
| Signing, combiner | `sign_combine_per_sig` |
| Preprocessing per slot | `pre_total_of_medians`, `pre_total_t_silent`, divided by `a·b` |
| End-to-end throughput | `e2e_throughput_sig_per_s` |

---

## 9. Status and limits of the recorded results

* `ops.csv` is complete for the three parameter sets, both sweeps and B-SPRINT/S-SPRINT.
* `e2e.csv` contains only `(32, 9, 3)`: that run stopped when it started `(64, 15, 10)` (see
  `results/e2e.log`). The two larger sets were measured separately with `e2e_large`
  (`results/e2e_large.csv`, `results/e2e_large.log`), 7 runs each on a shared machine, so their
  intervals are wide.
* `e2e.csv` currently has four `sprint_opt` rows of `(32,9,3)` duplicated at the end of the file
  (identical values). This does not affect `make_figures.py` (it reads into a dictionary and keeps the
  last copy) but they should be removed when re-running.
* The measurements are **preliminary**: one machine, one core, no network. Times are computation only.
* `sweep_pre_total` has only 3 samples; the confidence intervals there are not reliable.
* Sizes (`bytes_*`) are computed from encodings, not measured on a wire.

## 10. What is not implemented

* Publicly verifiable secret sharing (PVSS): `F_deal` is replaced by direct shares with a local batch check.
* Agreement on the dealer set (`F_acs`) and on the challenge vector of a row (`F_agr`), including certificates.
* Networking, share encryption, and durable one-time slot state.
* `Judge` for bad dealings, bad point messages and silence (types 1, 2 and 6 in the paper). Only `judge` for the signing phase exists.
* Point decoding and subgroup checks: points are passed in memory. Ed25519 has cofactor 8, while the proofs assume a group of prime order.
* Side-channel protection.

All timings are therefore computation only, measured on one core running the whole committee.

## 11. Earlier prototype

`src/blind_sprint.rs` and `src/bin/testblind.rs` implement an earlier, different design with standard
Schnorr verification. They are not the scheme of the paper and none of the paper's numbers come from
them. The remaining ECFFT code and benchmarks come from the upstream project that this repository
builds on.
