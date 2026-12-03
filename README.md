# qforge-lab-bb-circuits

Checks and data on **bivariate-bicycle (BB) qLDPC codes at the circuit level**, from an automated research lane, plus our independent re-checks. Two results, both modest and both with explicit limits.

## A. Two 144-qubit weight-8 BB codes that are *not* permutation-equivalent
Both codes live on `Z_12 × Z_6` (`HX = [A|B]`, `HZ = [Bᵀ|Aᵀ]`, monomials `x^a y^b`), both are `[[144, 16]]` with 72 distinct weight-8 rows in `HX` and in `HZ`:

| code | A | B | overlap histogram of the 72 weight-8 rows (#row pairs sharing 0 / 1 / 2 qubits) |
|---|---|---|---|
| "AGY-144" (4+4 terms) | 1 + x²y + x⁵y³ + x⁹y⁴ | 1 + xy² + x³y⁵ + x⁴y³ | {0: 1836, 1: 576, 2: 144} (HX and HZ alike) |
| "QEC-144" (3+5 terms) | 1 + y⁵ + x⁹y | 1 + x⁴y² + x⁵y⁴ + x⁶y² + x¹¹y⁵ | {0: 1692, 1: 792, 2: 72} (HX and HZ alike) |

**Argument.** If the stabilizer group contains no nonzero vector of weight ≤ 7 and its only weight-8 vectors are the 72 generator rows, then that set of 72 vectors is canonical, so its pairwise-overlap histogram is invariant under every qubit permutation (and under swapping X and Z). The histograms differ, so the two codes are not equivalent under qubit permutations (with or without an X↔Z swap).
**Checked with a SAT/DRAT argument, twice.** `rowspace(HX) = ker(HZ) ∩ ker(logical-Z reps)`; translation symmetry splits every nonzero vector into two sectors (qubit 0 set, or left block zero and qubit 72 set); for each code, each of HX/HZ, each sector we ask CaDiCaL for a vector of weight ≤ 7, and for a weight ≤ 8 vector avoiding all generator rows through qubit 0. All 16 instances per encoding are UNSAT with `drat-trim` VERIFIED. We did it with (i) the lane's own CNFs/proofs (replayed with drat-trim: 16/16 VERIFIED, `replay/drat_trim_their16.out`) and (ii) our own, differently built CNFs (`tools/ac12_check.py` → `data/ac12_independent.json`, 16/16 UNSAT + VERIFIED). Positive control: with the generator rows *not* blocked the left sector is SAT (a weight-8 stabilizer exists); the right-only sector is UNSAT there, as expected, since every generator row has both blocks nonzero.
**Limits.** This is non-equivalence under *permutations* only (not arbitrary Clifford or code-equivalence by other maps). It says nothing about whether one code is "better"; we did not re-derive the distance of QEC-144 (our earlier audit confirmed `d(AGY-144) = 12`). We do not know the provenance of the "QEC-144" parameters beyond the lane's reference list. Not a record or a new family.
Also reported by the lane but **not** established in this section: "Symons-192 has `11 ≤ d ≤ 16`" (superseded by Section C: `13 ≤ d ≤ 16`, conditional on the CNF encoding) (the upper bound is from a witness the lane's verifier re-checks; lower bound from DRAT leaves we did not replay) and "Symons-288 `10 ≤ d ≤ 24`" (the lane's own SAT witness has weight 28; the 24 is a *published* bound, not theirs).

## B. Depth-8 syndrome schedules and a matched 12-round circuit-level benchmark
`lane/ANTIGRAVITY_ac1_1_schedule_and_stim.py` (path line sanitized; otherwise verbatim) builds Stim circuits (Stim 1.16, `ldpc` BP+OSD-0 decoder: min-sum, 30 iterations, scaling 0.625) for five weight-6/8 BB codes with a naive sequential depth-12 schedule and an optimized depth-8 schedule, 12 rounds, uniform circuit-level depolarizing noise with `p` on 1Q/2Q gates, idle and SPAM, **Z-basis memory only**.
`data/ANTIGRAVITY_AC1_1_CERTIFIED.json` holds schedules, the 45 matched points, Wilson intervals.
* Independent schedule check (`tools/check_schedules.py`, pure Python, own implementation of ancilla/data collision and X/Z commutation-parity rules): all 10 schedules in the file pass; 3 planted corruptions (collision, wrong length, swaps) are rejected in `tests/`.
* Statistical replay (`data/ac11_reseed.json`, same circuits/decoder, **fresh seed**):

| point | shots | fresh failures | certified failures |
|---|---|---|---|
| AGY-144 depth-8, p = 0.002 | 2000 | 7 | 10 |
| AGY-144 naive depth-12, p = 0.002 | 2000 | 655 | 666 |
| IBM Gross-144 [[144,12,12]], p = 0.003 | 1000 | 26 | 34 |
| AGY-144 depth-8, p = 0.003 | 1000 | 72 | 92 |

  All consistent within sampling noise. We did **not** re-run all 45 points, and the simulation code is the lane's, not independent.

Block-failure counts out of shots (certified run), optimized schedules:

| p | 0.0005 | 0.001 | 0.002 | 0.003 | 0.004 |
|---|---|---|---|---|---|
| IBM Gross (w6, k=12) | 0/3000 | 0/3000 | 4/2000 | 34/1000 | 186/1000 |
| AGY-144 (w8, k=16) | 0/3000 | 1/3000 | 10/2000 | 92/1000 | 375/1000 |
| AGY-192 (w8, k=24) | 0/3000 | 0/3000 | 2/2000 | 56/1000 | 340/1000 |
| Symons-144 (w8, k=14) | 0/3000 | 0/3000 | 8/2000 | 72/1000 | 339/1000 |

**Honest reading.** Depth-8 schedules beat the lane's naive depth-12 schedule by large factors (≈ 42×–203× in block failure rate at p = 0.002), but the naive baseline is a deliberately simple sequential schedule, and the 203× figure rests on 2 failures out of 2000. **IBM's Gross code wins at p ≥ 0.003** and the codes are statistically indistinguishable from it at p ≤ 0.002 (0–10 failures). The comparison is not like-for-like: different `k` (12/14/16/24), check weight 6 vs 8, different `n`, "block failure" = any of `k` logicals flips, one memory basis, one decoder (BP+OSD-0), one noise model. No hardware, no QPU, no resource-estimate or RSA extrapolation.

## C. Addendum (Campaign 29): Symons-192 `d ≥ 13`, and a 600,000-shot dual-basis X/Z comparison
**Symons-192 [[192, 20, ≤ 16]]** (Symons–Rajput–Browne, arXiv:2511.13560; the 16 comes from their published bound and a weight-16 witness the lane re-validates, support in `data/c29/symons192_w12_drat_ledger.json`).
The lane split "is there a nonzero logical of weight ≤ 12" into translation sectors (L: qubit 0 in support; R: left block empty) and cube-and-conquered sector L into 52 cubes over an anchor literal. We re-ran `drat-trim` on all **53** proofs (52 L + 1 R, 1,932,170,237 bytes): **53/53 VERIFIED**, every proof's sha256 equals the ledger; the 52 cubes are prefix-free and cover exactly fraction 1 (exact `Fraction` arithmetic); all 52 leaf CNFs contain the identical 10,297 non-unit clauses and differ only in their cube units (plus 11 shared auxiliary units) (`replay/c29/`, `tools/c29/`). Hence no logical of weight ≤ 12 **in the CNF as encoded**, i.e. `13 ≤ d ≤ 16`. Limits: the base CNF encoding was written by the lane; our own independent encoding (previous audit) covered weight ≤ 11 only; the weight-13 attempt is incomplete (467/512) and is not claimed. Proofs are not committed (size); hashes and cubes are.

**Dual-basis memory comparison** (lane code, 12 rounds, uniform circuit-level depolarizing noise, `OSD_CS(4)` serial min-sum decoder with 100 iterations — not pooled with Section B, which used OSD-0; 50,000 shots per point, 12 points). Block failures / 50,000 (`data/c29/dual_xz_50k_counts.json`):

| code | X, p=0.0015 | X, p=0.0020 | Z, p=0.0015 | Z, p=0.0020 |
|---|---|---|---|---|
| IBM Gross-144 (w6, k=12) | 0 | 6 | 0 | 7 |
| Symons-144 (w8, k=14) | 7 | 29 | 0 | 14 |
| AGY-BB-192 (w8, k=24) | 13 | 35 | 6 | 36 |

Our recomputation (`tools/c29/xz_stats.py`): the lane's Wilson intervals are reproduced exactly. At p = 0.0020 IBM Gross has fewer block failures than Symons-144 in X (29 vs 6, exact conditional two-sided p = 1.2e-4) and than AGY-BB-192 in X (p = 4.9e-6) and Z (p = 9.0e-6); these survive a Bonferroni correction. Symons-144 vs IBM in Z (14 vs 7, p = 0.19) is **unresolved**; so are the p = 0.0015 comparisons except AGY-192 X. A possible X/Z asymmetry for Symons-144 (X > Z) is **suggestive only** (p = 0.016 and 0.032, not significant after correcting for 6 tests). "Unresolved" never means "equivalent". Same caveats as Section B: different `k`, weights and `n`; block failure = any of `k` logicals; one noise model; one decoder; simulation code is the lane's; no hardware.

## Reproduce
```
python3 tools/check_schedules.py && python3 -m unittest discover -s tests
CADICAL=/path/cadical DRAT_TRIM=/path/drat-trim python3 tools/ac12_check.py        # ~20 s, writes out/ac12_independent.json
# needs stim, ldpc, scipy, numpy:
python3 tools/ac11_reseed.py                                                       # a few minutes, fresh seed
```
DRAT proofs are not committed (Section A: regenerated by `tools/ac12_check.py`; Section C: the lane's proofs, checkable with `LANE_R29=... DRAT_TRIM=... python3 tools/c29/ae12_dratcheck.py <cores> 0/1`).
`python3 tools/c29/xz_stats.py` recomputes the Section C statistics from the committed counts.

MIT licensed.
