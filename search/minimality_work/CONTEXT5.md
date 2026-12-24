# Round-5 briefing (read after CONTEXT2.md, CONTEXT3.md and CONTEXT4.md, which it extends)

In the repository now (exclusions/13-pair-reduction.md, Section 6, statements 3.63-3.72, all verified): vertex
splitting and upward closure (n_min <= 32 iff (10,10,12) or (10,11,11) is realizable), exact pairs (none below 33
events), Corollary 3.66, blow-up reduction, Lemma 3.68 (one-line tail = Lemma T), Lemma 3.69 / Theorems 3.70-3.71
(dimension 20), Proposition 3.72 (3-path coupling, cubic identity). Next free statement number: 3.73.

## Verified in round 4 (referee reports: round4/verify-*/VERDICTS.md; all claims with proofs in
## round4/round4_results.json, keys "attack:<key>" and "verify:<key>"; running logs round4/<key>/NOTES.md)
Everything below is verified (every step re-derived by an adversarial referee; fixable gaps fixed as stated there).
* twoten (round 3, refereed in round 4; claims in round4/verify-twoten/claims.json, proofs in round3/twoten/NOTES.md):
  SECTOR lemma (E q = Pi_Z q - q/2 on Q = S_Y cap S_X^perp; ||P_Q g_z||^2 <= 1 - 9c_z; two-sector trace formula),
  TRINE lemma, THEOREM NT (two 10-contexts of (10,10,x), any d: never eight common trine planes), THEOREM SC
  ((10,10,11): C-sectors parallel or t > 0; the 8 smallest (kappa_j - 1/2)^2 sum to <= 2t), CONN (only for positive
  realizations: pair supports with a 10-context are connected, any d), HALL, PARSEVAL, MERGEQ, NOGO, DEG1.
* rank1: R3-F6 (rank r of E on S_A gives 9 - 2r <= n_t <= 9 - r common trine planes, E = 0 on them), RK1-TRIPLE
  (Pi_Y l perp Pi_Z l for rank one; tr(P_L Pi_Y Pi_Z) = (1 - r)/8 in general), RK1-ID (exact rank-one calculus: Gram
  matrix Pi_A Pi_X Pi_A = P + P_U/4 + nu_X ll^* + (kappa_X l^* + l kappa_X^*)/2, row/column formulas), RK1-CHAR (fixed:
  n_t = 8 iff kappa = 0; the cosine 1/2 can have multiplicity 9 when nu_Y = 1/4), RK1-8 (eight planes impossible in
  (10,10,x); in (10,11,11) they force the generic tail, d in {20, 21, 22}, d = 20 being (i-gen)), GP8 (the Gram-phase
  step of Lemma T needs only (T1), (T2) and a connected D_X; so with eight planes in (10,11,11) D_Y and D_Z are both
  disconnected), RK1-7 (seven-plane normal form; fixable gap fixed), RK1-SPLIT (splits leave E on S_A unchanged).
* aligned: AL-SPLIT (splitting Y- or Z-events preserves alignment: cases (|Y|,|Z|) in {(10,12),(12,10),(11,11)}),
  R3-AL-CALC, AL-POS (X = Pi_A Pi_Y Pi_Z Pi_A = P - Q Hermitian, Q = sum_j q_j u_j u_j^*, q_j = kappa_j(1-kappa_j)/2,
  Q_aa = c_a; Re X_ab >= q_min (c_a + c_b)/(2 s_a s_b) > 0; the N_Y(a) are ten distinct, pairwise non-nested sets, same
  for N_Z(a); every pair of A has 3-paths in both orders), GEN-3PATH, AL-SPERNER-YZ, AL-DEG2 (all cross-degrees >= 2),
  R3-AL3, R3-U3, AL-NI (computer-assisted, exact fractions: aligned excluded if all kappa_j within 0.079 of 2/3 or within
  0.118 of 1/3), AL-FORMS (fixed: one sentence overstated), AL-ISO-INT.
* dim19: R3-DEG1 (fixed; an event with one neighbour y in another context: c_x/(1 - c_x) <= c_y(1-9c_y)/(1-3c_y)^2 <=
  1/24, so c_x <= 1/25), DEG1-COUNT (a context X has at most floor(25(|X| - 9)/16) cross-degree-one events; a 10-context
  at most one), HALL-H, D19-DEG1, DEG1-E (a degree-one event makes tr(P E^2) <= 9c_a/4 on the 8-dim A' cap w_a^perp),
  BLOCK-L1 (fixed), GLOBAL-ID (Schur-complement identity; in d = 19 the Gram matrix of the C-components orthogonal to
  S_A + S_B vanishes; nonzero rank-one block on twins for (10,10,11) splits).
* Not verified / conjectures: RK1-CONJ, CONJ-DEG1-19, round-3 Theorem A1 (re-read, no error found, not refereed).

## Open (what round 5 attacks)
* Eight common trine planes in (10,11,11) (generic tail, d = 20, 21, 22; d = 20 is (i-gen)).
* Rank one with seven planes, in all four partitions (smallest instance: d = 19 (10,10,10)).
* The aligned case for (|Y|,|Z|) in {(10,12),(12,10),(11,11)} outside the near-isoclinic region.
* The general nine-block regime; d = 19; Conjecture 3.58.

## CACHING AND TIME RULES (mandatory; as in CONTEXT4.md but with round5)
Working folder /home/user/threecontext/search/minimality_work/round5/<your-key>/ (never run git; a background job
commits it every 10 minutes, *.log files under 2 MB included). Running log NOTES.md (VERDICTS.md for referees): append
after every significant step, at least every 15-20 minutes. If it exists when you start, read it and continue.
Small scripts, OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1, foreground commands under 2 minutes. Check `date -u`; the
deadline in your task is binding: then stop, write the final report into the log, and return it.
