# Docking parity over 5 seeds: rustdock-vina vs AutoDock Vina 1.2.7 (vina scoring)

PoseBusters benchmark set (424 complexes), docked with seeds 42, 1, 2, 3, 4; otherwise the protocol of the single-seed report. Rates are over all 424 complexes, as mean ± standard deviation over the seeds.

Docked on 2026-10-31 with rustdock at commit `9d76d73` (9d76d73, between v0.3.0 and v0.4.0) against AutoDock Vina 1.2.7. That build predates v0.4.0, so the per-complex rows below do not match today's binary: #27's intra-pair fix shifts the search trajectory. On a 120-complex sample re-docked with v0.5.0, top-1 success moves +1.7 pp on each set and about 5% of complexes change outcome in one direction or the other -- inside the seed-to-seed spread reported here, but the aggregate claim is what carries over, not the individual rows.

| | AutoDock Vina | rustdock-vina |
|---|---|---|
| Docked without error (%) | 100.0 ± 0.0 | 100.0 ± 0.0 |
| Top-1 success (< 2 A, %) | 55.2 ± 0.8 | 55.5 ± 0.8 |
| Any-mode success (< 2 A, %) | 78.3 ± 1.4 | 78.6 ± 0.5 |
| Median top-1 RMSD (A) | 1.77 ± 0.03 | 1.76 ± 0.02 |
| Top-1 PoseBusters-valid (%) | 94.2 ± 0.5 | 94.1 ± 0.6 |
| Median wall time (s) | 5.4 ± 0.3 | 4.5 ± 0.0 |
| Complexes whose top-1 outcome changes with the seed | 58 | 53 |

## Paired comparison (424 complexes both docked with every seed)

- Top-1 success, rustdock minus Vina: +0.3 percentage points (95% bootstrap CI -1.0 to +1.6; Wilcoxon signed-rank p = 0.48 on each complex's success rate over the seeds).
- Top-1 affinity, rustdock minus Vina: median -0.005 kcal/mol over all complexes and seeds; rustdock's is lower (better) in 22% and higher in 15% of docks (by more than 0.05 kcal/mol).

## Per seed

Top-1 successes, and McNemar's exact test on the complexes only one tool solved with that seed.

| Seed | Vina | rustdock | Only Vina | Only rustdock | McNemar p |
|---|---|---|---|---|---|
| 42 | 236/424 | 239/424 | 12 | 15 | 0.70 |
| 1 | 237/424 | 233/424 | 19 | 15 | 0.61 |
| 2 | 230/424 | 233/424 | 14 | 17 | 0.72 |
| 3 | 237/424 | 239/424 | 12 | 14 | 0.85 |
| 4 | 231/424 | 233/424 | 13 | 15 | 0.85 |
