# Round-4 briefing (read after CONTEXT2.md and CONTEXT3.md, which it extends)

Base briefing (setup, notation, rules, test realizations): `search/minimality_work/CONTEXT2.md`.
Round-3 briefing (round-2 verified results GF, THM-S18, K2, T1-RIGID, COR-OPEN; dead ends): `CONTEXT3.md`.
Proved results in the repository: `exclusions/13-pair-reduction.md` (Prop 3.52 - Cor 3.62; next free number 3.63).
Round-3 material (paths relative to /home/user/threecontext/search/minimality_work/round3/):
`twoten/NOTES.md`, `frame/NOTES.md`, `dim19/NOTES.md` (running logs with proofs and check scripts),
`verify-d20/VERDICTS.md` (referee report on the round-2 d20 and dim19 claims). Round-2 material: `../round2/`.

## Open problem, current reduction
n_min in [30, 33], d_min in {19, 20}. Open partitions: (10,10,10), (10,10,11), (10,10,12), (10,11,11).
* SPLIT (verified by the main session; twoten/NOTES.md entry 2). Replace g_u (u in context X) by a g_u + b e and add
  -conj(b) g_u + conj(a) e to X (e a new unit vector orthogonal to everything, a, b nonzero, |a|^2 + |b|^2 = 1): a
  realization with one more event in X and one more dimension, twins u', u''. Hence realizability is upward closed:
  (10,10,10) => (10,10,11) => (10,10,12) and (10,10,11) => (10,11,11). So
  n_min <= 32  <=>  (10,10,12) or (10,11,11) is realizable (in some dimension);  n_min = 30 <=> (10,10,10) realizable;
  d_min = 19 <=> (10,10,10) realizable in d = 19 (Theorem 1.6). Every exclusion of a larger partition excludes the
  smaller ones; conversely the larger partitions contain all splits of the smaller ones (a split of a d = 19
  (10,10,10) is a (10,10,11) in d = 20 and a (10,10,12) in d = 21, so Cor 3.56's bounds d >= |C| + 9 are sharp modulo
  d = 19). A minimal counterexample is twin-free.
* COR-OPEN (verified, Corollary 3.62): every pair (A, Y) with |A| = 10 in an open partition has S_A cap S_Y = C psi,
  exactly nine principal-angle blocks (u_j, v_j, kappa_j in (0,1)), no A-sector, sum_j (kappa_j - 1/2)^2 = 1/4 - sigma,
  sigma in [0, 1/4]. Any 10-event context there has <= 2 rigid events (Cor 3.2: none in (10,10,x)).
* Conjecture 3.58 (any two contexts have >= 21 events) would exclude (10,10,x) for every x and leave only (10,11,11).

## Verified in round 3 (referee: round3/verify-d20/VERDICTS.md, every step re-derived, 28 numerical instances)
* D20-6 Lemma P (exact pairs). If Pi_Z E Pi_X = 0 then every X-Z edge has overlap 3 s_x s_z, every neighbourhood mass
  is 1/3 in both directions, sum_z c_z |N_X(z)| = |X|/3, so |X| <= 11 forces a Z-event with three rigid X-neighbours,
  hence (Theorem 3.1) >= 12 events in both other contexts. In every realization with <= 32 events, no pair is exact.
* D20-7 Corollary P2. Equality k = |X| - 8 in Theorem 3.53(b) makes (X, Z) exact. Hence two contexts with <= 11 events
  each meet in dimension <= min - 9 (in particular S_A1 cap S_A2 = C psi in (10,10,12)); in (11,11,11), and for any two
  11-event contexts, pairwise intersections have dimension <= 2, in every dimension.
* D20-1 (blow-up reduction). A (10,10,10) realization in d = 19 gives a positive (10,11,11) realization in d = 20
  (blow up a B-C edge, Prop 1.10; the new direction lies in S_B cap S_C and is orthogonal to S_A).
* D20-3 Lemma T (one-line tail): |A| = 10, |X| <= 11, (T1) E g = <l|g> h on S_A, (T2) Pi_A Pi_X Pi_A = P +
  (Pi_A - P - ll^*)/4 + nu ll^*, (T3) Pi_X(2h - l) = 0  =>  nu = 1, i.e. l in S_A cap S_X. (Citation fix: the
  intersection S_A cap S_X = C psi in all open partitions follows from Cor 3.56 and, for (A1, A2) in (10,10,12), D20-7.)
* D20-2 shape lemma, D20-4 Theorem A' ((10,11,11) in d = 20: every pair has nine blocks; eight common trine planes only
  in the open sub-case (i-gen), x1 = <q|l> != 0), D20-5 Theorem B' ((10,10,11) and (10,10,10) in d = 20: no eight common
  trine planes, every pair nine blocks), D20-8 (partial identities for (i-gen)), D20-9 (erratum, already fixed).
* P1 (any d): T_xx' = <g_x|Pi_Y Pi_Z + Pi_Z Pi_Y|g_x'> = <E g_x|E g_x'> + (9/4) s_x s_x' for x != x' in X, so
  |T_xx' - (9/4) s_x s_x'| <= (9/4) sqrt(delta_x delta_x'), delta = 1/9 - c.
* M identity: V^* E^2 V = I/4 - (3/4) Y + Y^3 - (9/4) s s^T (G = V^*V = I + Y). The claimed classification of
  nonnegative cubics was false (family (y - r)^2 (y + 2r), r in [1/2, 2]); M (r = 1/2) is still the best for the
  cross-context consequence c_a + c_b <= 1/9 at pairs without a 3-walk.

## Claimed in round 3, NOT yet verified (use with care, say so, re-derive what you build on)
* twoten/NOTES.md: SECTOR lemma (E q = Pi_Z q - q/2 on Q = S_Y cap S_X^perp; ||P_Q g_z||^2 <= 1 - 9c_z; two-sector
  trace formula 4 tr(P_V E^2) = dim V - 8 sum t_i <= |Y| - 9, t_i <= 1/8); TRINE lemma (E = 0 on common trine planes);
  THEOREM NT (in (10,10,x), any d, the two 10-event contexts never have eight common trine planes); THEOREM SC
  ((10,10,11): the C-sectors are parallel or t > 0, and the 8 smallest (kappa_j - 1/2)^2 sum to <= 2t); CONN (pair
  supports with a 10-context connected, any d); HALL; DEG1 (a degree-one neighbourhood N_Y(a) = {b} forces
  c_a <= c_b(1-9c_b)/(1-3c_b)^2 <= 1/24); PARSEVAL (J subset S_C reformulation); MERGEQ (D_X-graph merge criteria).
* frame/NOTES.md: (B1)-(B5) exact identities (Q = I + 4(X + X^*), leakage spaces H_Z of dim <= |Z| - 10, ...);
  aligned-family calculus (AL1)-(AL3), (AL5) (sigma_AY = 0: K = P - C, M_Z = (I+K)/2, M_Y = K^2; Z-neighbourhoods are
  the level sets s_N^T C_N^{-1} s_N = 1); entry 4: ISOCLINIC ALIGNED CASE EXCLUDED (aligned + isoclinic => kappa = 2/3,
  all c = 1/10, |Y| >= 45); entry 6: rank Omega = r gives between 9 - 2r and 9 - r common trine planes; (U1)-(U3)
  uncovered-pair lemmas (a pair with no common neighbour in Y or Z has <b|E|a> = -(3/2) s_a s_b, so 9c_a + c_b <= 1).
* dim19/NOTES.md: O1 (d = 19: p_w + q_w <= 10), O2, O3, identity I1 and the operator D_AB, Theorem A1 (aligned d = 19
  triple: every cross-degree >= 2), principal-coordinate form of D_AB (entry 4); "D_AB > 0" is NOT a consequence of the
  subspace geometry (entry 5: counterexamples among low-rank perturbations).

## Dead ends (do not repeat; see CONTEXT3.md for the older ones)
* Trace-level identities; perturbation in sigma alone; near-rigid Theorem 3.1 alone; plain covering counts (CONTEXT3).
* The S18 over-coverage mechanism is absent in the nine-block regime: in (10,11,29) uncovered pairs have Dl > 0 and are
  paid for by heavy coverage in the large context (frame entry 2).
* Fixed-pair convex SDP / light cone without zero patterns gives exactly sigma >= 0; per-event slack identities add
  nothing beyond the trace identity (Fillmore / Schur-Horn); general frames on A and B carry nothing beyond Lemma 1.1
  and the edge formula; the sector budget and per-event sector bound are trace-level (twoten D1-D9).
* Every argument for (10,10,11) or (10,11,11) must survive the splits / blow-ups of a d = 19 (10,10,10): the case
  q_A || q_B (S_C meets J_AB) of (10,10,11) and shape (ii) of (10,11,11) in d = 20 contain them.

## CACHING AND TIME RULES (mandatory)
Your working folder is /home/user/threecontext/search/minimality_work/round4/<your-key>/ (inside the repository;
never run git: a background job commits and pushes this folder every 10 minutes). Keep a running log NOTES.md (or
VERDICTS.md for referees) there: after every significant step (lemma proved or refuted, numerical check, dead end,
new idea), append a short entry with the exact statement, status and proof or evidence. If the file already exists
when you start, read it first and continue from it. Keep scripts small; no files above 1 MB;
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; foreground commands under 2 minutes.
The session runs under a usage limit that can stop you without warning: write to NOTES.md often (at least every
15-20 minutes of work), so nothing is lost. Run `date -u` now and then; the deadline given in your task is binding:
at the deadline stop exploring, write the final report into NOTES.md, and return it.
