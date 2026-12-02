# Docking parity over 5 seeds: rustdock-vina vs AutoDock Vina 1.2.7 (vinardo scoring)

CASF-2016 core set, subset `full` (280 complexes), docked with seeds 42, 1, 2, 3, 4; otherwise the protocol of the single-seed report. Rates are over all 280 complexes, as mean ± standard deviation over the seeds.

Docked on 2026-10-31 with rustdock at commit `9d76d73` (9d76d73, between v0.3.0 and v0.4.0) against AutoDock Vina 1.2.7. That build predates v0.4.0, so the per-complex rows below do not match today's binary: #27's intra-pair fix shifts the search trajectory. On a 120-complex sample re-docked with v0.5.0, top-1 success moves +1.7 pp on each set and about 5% of complexes change outcome in one direction or the other -- inside the seed-to-seed spread reported here, but the aggregate claim is what carries over, not the individual rows.

| | AutoDock Vina | rustdock-vina |
|---|---|---|
| Docked without error (%) | 100.0 ± 0.0 | 100.0 ± 0.0 |
| Top-1 success (< 2 A, %) | 52.4 ± 1.1 | 53.2 ± 1.1 |
| Any-mode success (< 2 A, %) | 73.5 ± 2.9 | 73.6 ± 1.1 |
| Median top-1 RMSD (A) | 1.84 ± 0.07 | 1.81 ± 0.07 |
| Top-1 PoseBusters-valid (%) | 92.4 ± 0.9 | 91.9 ± 0.6 |
| Median wall time (s) | 4.4 ± 0.1 | 3.5 ± 0.0 |
| Complexes whose top-1 outcome changes with the seed | 39 | 34 |

## Paired comparison (280 complexes both docked with every seed)

- Top-1 success, rustdock minus Vina: +0.8 percentage points (95% bootstrap CI -0.5 to +2.1; Wilcoxon signed-rank p = 0.28 on each complex's success rate over the seeds).
- Top-1 affinity, rustdock minus Vina: median -0.002 kcal/mol over all complexes and seeds; rustdock's is lower (better) in 15% and higher in 14% of docks (by more than 0.05 kcal/mol).

## Per seed

Top-1 successes, and McNemar's exact test on the complexes only one tool solved with that seed.

| Seed | Vina | rustdock | Only Vina | Only rustdock | McNemar p |
|---|---|---|---|---|---|
| 42 | 144/280 | 153/280 | 4 | 13 | 0.05 |
| 1 | 146/280 | 145/280 | 9 | 8 | 1.00 |
| 2 | 152/280 | 147/280 | 10 | 5 | 0.30 |
| 3 | 146/280 | 151/280 | 6 | 11 | 0.33 |
| 4 | 146/280 | 149/280 | 11 | 14 | 0.69 |
