# Docking parity over 5 seeds: rustdock-vina vs AutoDock Vina 1.2.7 (vinardo scoring)

PoseBusters benchmark set (424 complexes), docked with seeds 42, 1, 2, 3, 4; otherwise the protocol of the single-seed report. Rates are over all 424 complexes, as mean ± standard deviation over the seeds.

Docked on 2026-10-31 with rustdock at commit `9d76d73` (9d76d73, between v0.3.0 and v0.4.0) against AutoDock Vina 1.2.7. That build predates v0.4.0, so the per-complex rows below do not match today's binary: #27's intra-pair fix shifts the search trajectory. On a 120-complex sample re-docked with v0.5.0, top-1 success moves +1.7 pp on each set and about 5% of complexes change outcome in one direction or the other -- inside the seed-to-seed spread reported here, but the aggregate claim is what carries over, not the individual rows.

| | AutoDock Vina | rustdock-vina |
|---|---|---|
| Docked without error (%) | 100.0 ± 0.0 | 100.0 ± 0.0 |
| Top-1 success (< 2 A, %) | 49.8 ± 0.6 | 49.5 ± 0.8 |
| Any-mode success (< 2 A, %) | 71.8 ± 0.9 | 70.5 ± 0.7 |
| Median top-1 RMSD (A) | 2.01 ± 0.02 | 2.04 ± 0.06 |
| Top-1 PoseBusters-valid (%) | 93.7 ± 0.7 | 93.1 ± 0.4 |
| Median wall time (s) | 5.8 ± 0.1 | 4.7 ± 0.1 |
| Complexes whose top-1 outcome changes with the seed | 55 | 59 |

## Paired comparison (424 complexes both docked with every seed)

- Top-1 success, rustdock minus Vina: -0.3 percentage points (95% bootstrap CI -1.5 to +0.8; Wilcoxon signed-rank p = 0.57 on each complex's success rate over the seeds).
- Top-1 affinity, rustdock minus Vina: median -0.001 kcal/mol over all complexes and seeds; rustdock's is lower (better) in 18% and higher in 15% of docks (by more than 0.05 kcal/mol).

## Per seed

Top-1 successes, and McNemar's exact test on the complexes only one tool solved with that seed.

| Seed | Vina | rustdock | Only Vina | Only rustdock | McNemar p |
|---|---|---|---|---|---|
| 42 | 210/424 | 213/424 | 13 | 16 | 0.71 |
| 1 | 214/424 | 211/424 | 16 | 13 | 0.71 |
| 2 | 211/424 | 204/424 | 20 | 13 | 0.30 |
| 3 | 208/424 | 209/424 | 15 | 16 | 1.00 |
| 4 | 213/424 | 212/424 | 18 | 17 | 1.00 |
