# Docking parity over 5 seeds: rustdock-vina vs AutoDock Vina 1.2.7 (vina scoring)

CASF-2016 core set, subset `full` (280 complexes), docked with seeds 42, 1, 2, 3, 4; otherwise the protocol of the single-seed report. Rates are over all 280 complexes, as mean ± standard deviation over the seeds.

Docked on 2026-10-31 with rustdock at commit `9d76d73` (9d76d73, between v0.3.0 and v0.4.0) against AutoDock Vina 1.2.7. That build predates v0.4.0, so the per-complex rows below do not match today's binary: #27's intra-pair fix shifts the search trajectory. On a 120-complex sample re-docked with v0.5.0, top-1 success moves +1.7 pp on each set and about 5% of complexes change outcome in one direction or the other -- inside the seed-to-seed spread reported here, but the aggregate claim is what carries over, not the individual rows.

| | AutoDock Vina | rustdock-vina |
|---|---|---|
| Docked without error (%) | 100.0 ± 0.0 | 100.0 ± 0.0 |
| Top-1 success (< 2 A, %) | 54.3 ± 0.7 | 53.1 ± 0.9 |
| Any-mode success (< 2 A, %) | 79.6 ± 0.7 | 77.6 ± 1.6 |
| Median top-1 RMSD (A) | 1.65 ± 0.06 | 1.75 ± 0.04 |
| Top-1 PoseBusters-valid (%) | 92.3 ± 0.6 | 92.5 ± 0.8 |
| Median wall time (s) | 4.1 ± 0.1 | 3.1 ± 0.1 |
| Complexes whose top-1 outcome changes with the seed | 28 | 19 |

## Paired comparison (280 complexes both docked with every seed)

- Top-1 success, rustdock minus Vina: -1.1 percentage points (95% bootstrap CI -2.6 to +0.3; Wilcoxon signed-rank p = 0.02 on each complex's success rate over the seeds).
- Top-1 affinity, rustdock minus Vina: median -0.007 kcal/mol over all complexes and seeds; rustdock's is lower (better) in 18% and higher in 11% of docks (by more than 0.05 kcal/mol).

## Per seed

Top-1 successes, and McNemar's exact test on the complexes only one tool solved with that seed.

| Seed | Vina | rustdock | Only Vina | Only rustdock | McNemar p |
|---|---|---|---|---|---|
| 42 | 154/280 | 147/280 | 9 | 2 | 0.07 |
| 1 | 153/280 | 150/280 | 6 | 3 | 0.51 |
| 2 | 151/280 | 152/280 | 6 | 7 | 1.00 |
| 3 | 153/280 | 149/280 | 9 | 5 | 0.42 |
| 4 | 149/280 | 146/280 | 9 | 6 | 0.61 |
