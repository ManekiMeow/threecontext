# Round 8 writer log

Start: Fri Dec 25 12:03:38 UTC 2026. Deadline (150 min): 14:33:38 UTC.

No git commands are run (main session reviews and commits).

## Plan
- Read CONTEXT2-8, exclusions/13-pair-reduction.md, exclusions/README.md, RESULTS.md.
- TASK 0: proofread 3.89-3.104 against round6 sources.
- TASK 1: write round-7 results as 3.105 onward, groups (1)-(5) in priority order.
- Update intro list of Section 7, Open questions, header Statements line, computation-file list, README row 13, RESULTS.md rows (2),(4), section 3.10, Open bullet, Files.

## Log

### TASK 0 (12:04-12:07 UTC; date -u at the end: 12:07:01)
- Read CONTEXT2-8, exclusions/13 Section 7 (intro, 3.89-3.104, Open questions), round-7 writer log.
- Dumped round6_results.json claims/verdicts (scratchpad only) and compared 3.89-3.104 statement by statement:
  3.89 RK2-HALF/RK2-DUAL; 3.90 RK2-DEG+/RK2-D5 (re-checked the (alpha), (beta) certificates: 8x^2+6y^2 = 32x^2/3 = 1,
  sum V = 32x, max row 4x, bound sqrt(3/8); (beta) B_V^T B_V = [[0.8328, 0.32],[0.16, 0.68]] recomputed, sum V = 9.52,
  max row 1.2, 89/150); 3.91 S2-BUDGET/S2-DEG34 (signs of Delta_XY, (e), (f), (g)); 3.92 R6-ORDFORM/R6-ORD/R6-GOOD8
  (mu = 8/45, 4/15, 1/4 -> 2/5, 3/5, 3/4); 3.93 R6-FAR (table r = 1..9 recomputed from 8(r-1)(s-1)+9(r+s-2) < 81),
  R6-PINT; 3.94 R6-MIN (steps 1-5 against the source formulae); 3.95 RK2-ID/RED; 3.96 RK2-POLAR/RK2-56 (q^2 minimum
  0.111373, mixed bound 0.57017, sigma < 0.1387, ||Upsilon||^2 < 0.0347, sum < 0.18493); 3.97 S2-SHAPE/ZDISC/SPARSE/DEG-C
  (nu_*(x) values and the referee's 0.8111, 0.7352 recomputed); 3.98/3.99 (thresholds 0.54, 0.58/0.70/0.745, 1.86, 0.28,
  0.0577, 0.52, 0.226); 3.100 (R6-Z9, R6-SIG, tr E^3 <= 3 sigma); 3.101-3.104 (C8-*; 1/33, 1/12, K-ranges -7 <= K <= 9
  <=> nu <= 1/7 or nu >= 1/3, K <= 9/7 <=> nu >= 5/6, the star inequality from (*) with p = 1).
- Cross-references checked: Lemma 3.74(b), Prop 3.82(a), Cor 3.62, Prop 3.83(b) (u >= 16/25), Theorem 3.1 of [01] and
  Corollary 3.2 of [03] exist where cited; Checks numbers of 3.102 agree with the referee's final summary table (68 edges,
  261 realizations).
- Result: no transcription error found in 3.89-3.104; no change made in TASK 0.
