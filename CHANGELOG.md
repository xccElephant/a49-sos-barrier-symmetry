# Changelog

All notable changes to `a49-sos-barrier-symmetry` are documented here.

## [2.0.0] — 2026-12-19

Major self-contained expansion of `v1.0.0` (`aiXiv:2612.07093`, `hexagon:2612.03946v1`). Open Quantum Problem A49 (`K = 24` vs `K = 25`) remains open.

### Added — Local Symmetry Classification (Theorem 2)
- **Two-site parity split (`13 + 12`):** Proved without a purity hypothesis that every two-site product Pauli symmetry splits any genuine `((7,25,2))_2` code into eigenspaces of dimensions 13 and 12 and forces zero one-site means on both marked sites.
- **Exact exclusion of projective order 6:** Excluded all 17 canonical order-6 signatures (`1122222` via antipodal unitary splitting into two `R_3`-invariant `((5,6,2))_2` subcodes and `46 != 30`; `1222223` via full-fiber purity forcing and exact weight/erasure polynomial bounds), reducing allowed element orders to `{1, 2, 3, 4, 8}`.
- **Order-8 purity forcing and physical Clifford-hierarchy dichotomy:** Proved that all 84 post-parity profiles across the three surviving order-8 signatures (`1122444`, `1222344`, `1223444`, including the explicit minor bound `1 <= d_1, d_3 <= 4` in `1222344`) force purity, excluded all 11 diagonal involution equivalence classes (cyclic `C_8` diagonal subgroup), and proved via Klein's classification of finite subgroups of `SO(3)` that in a single fixed product basis per site all of `G` lifts into the third physical Clifford level `C_3^(7)` (and into `C_2^(7)` whenever no order-8 element occurs, in particular for every impure code).
- **Independent symmetry verifiers:** Added `src/verify_orders_6_8.cpp` (independent C++17 order-6/8 sieve) and `src/verify_symmetry_v2.py` (stdlib-only Python verifier for order-6/8 sieves, rational identities, 11 `joint8` classes, `1 <= d_1, d_3 <= 4`, single-orbit `W_{ij}` variances, and certificate parity).

### Added — Coupled Degree-Six SDP Barriers and Open Frontier (Theorem 3)
- **Single-orbit factorization and four-copy closure barrier:** Demonstrated exact positive `A_2`-variance refuting `logical-eight.json.gz` as a single-code orbit, introduced rank-1-covariance four-copy tensors `factorized.json.gz` (pure) and `uniform.json.gz` (`r_i = 1/7000`), and proved that every four-copy positive operator inequality on `(P, Q)` is closed under degree-8 encoding SOS.
- **Exact rational coupled degree-6 certificates (`K = 25`):** Added `pure-{central,lo,hi,rains}.json.gz` (9,769 entries, 354 independent blocks / 10,079 rows / rank 7,535; including the 31-term `S_4` repeated-axis syzygy, 170 continuous `SO(3)` rotation checks, cross-site coherence, and 6 foreign-site partition stacks) and `biased-{cuts,lo,hi,rains}.json.gz` (20,178 entries, 208 independent blocks / 5,190 rows / rank 4,654; including the 457-row nonorthogonal repeated-frame system, exact impure erasure-complement projection `Pi_i = (R_i^2 - r_i I)/(1-r_i)`, sharp and universal `54/59` two-sided localizers, and 152 spectator identities), plus continuous affine/Bernstein coverage of the entire admissible `p_3` interval `[L, U]` (`106` pure and `82` biased continuation PSD checks).
- **Self-contained exact verifier:** Added `src/standalone.py` (exact FLINT/rational replay supporting `--only pure` and `--only bias`, with exact positive-eigenvalue brackets `h/10^24`, Rains `K=24` controls, GHZ biased-scope counterexample, 6 random 7-site impure controls, and unrestricted `K=26` dual replay).
- **Explicit degree-6 non-saturation cut:** Added `certificates/next-cut.json` and `certificates/next-values.json` documenting the active 3-coordinate inequality `4 m(AAbPb) + 4 m(AAbPab) + m(AABaaB) >= 0`, which passes on Rains (`5/56`) and on the pure `K=25` witness (`> 0`) while strictly refuting the entire displayed biased chord (`< 0`).

### Changed
- Expanded `paper/main.tex` / `paper/main.pdf` to 26 pages with an explicit v2.0.0 revision note.
- Updated `verify_all.sh` (adding `--stdlib-only` option) and `.github/workflows/verify.yml` (three parallel CI jobs covering v1/symmetry stdlib checks and v2 pure/biased FLINT replays).
- Updated `CITATION.cff`, `README.md`, and `SHA256SUMS`.

## [1.0.0] — 2026-12-18

Initial public release (`aiXiv:2612.07093`, `hexagon:2612.03946v1`).
- Established sharp scalar SOS cutoffs at `K = 25` for degree-4 projector and degree-8 encoding isometry systems (`quartic.json.gz`, `logical-eight.json.gz`).
- Provided a single unbinned integer dual certificate excluding `K = 26` (`general-26.json.gz`).
- Proved finiteness, solvability, faithfulness, element orders in `{1, 2, 3, 4, 6, 8}`, order-3 support `>= 6`, and `|T_3| <= 3` (`verify_orders.cpp`).
