# Round-3 briefing (read after CONTEXT2.md, which it extends)

Base briefing (setup, notation, rules, test realizations): `search/minimality_work/CONTEXT2.md`.
Proved results of rounds 1-2 in the repository: `exclusions/13-pair-reduction.md` (Prop 3.52 - Conj 3.58).
Round-2 material (all paths relative to /home/user/threecontext/search/minimality_work/round2/):
`workflow_output.json` (structured claims with full proofs; key "result"), `stability/NOTES.md`, `d20/NOTES.md`,
`dim19/NOTES.md`, `verify-stability/VERDICTS.md` (referee report).

## Verified in round 2 (adversarial referee: every step re-derived; see verify-stability/VERDICTS.md)

Setting: a three-context GHZ realization, all events of positive probability; s_x = <g_x|psi> > 0, c_x = s_x^2,
u_x = 1 - 9c_x = 4||E g_x||^2 (Lemma 1.1). For a 10-event context A: sum_A u_a = 1.

* GF (general frame of a 10-event context, no hypothesis). y_a = (3 s_a, 2 E g_a) in C (+) C^d are unit vectors with
  sum_A y_a y_a^* = 9 (+) Omega, Omega = 4 E Pi_A E >= 0, tr Omega = 1 (rank <= 9). For every event w outside A, with
  x_w = (s_w, g_w): y_a^* x_w = <g_a|g_w> on edges (edge formula), so
  Lambda_{N_A(w)} x_w = (3 s_w, 2 E Pi_A g_w), Lambda_N := sum_{a in N} y_a y_a^*.
  Pair defects Dl_ab = |y_a^* y_b|^2 - 9c_a - 9c_b + 1 satisfy sum_{a<b} 2 Dl_ab = tr Omega^2 - 1 <= 0
  (= 0 iff Omega has rank one).
* THM-S18. A 10-event context A and another context Y with S_A cap S_Y = C psi, eight principal-angle blocks plus an
  A-sector Cq (q perp S_Y) ("S18"; then sigma_AY = 0, the blocks are trines, Omega is rank one, y_a in C^2): the third
  context Z has >= 12 events, and >= 13 if A has >= 5 non-rigid events. Proof: Bloch deficiency vectors d_a on the
  sphere |d - z| = 1, exact pair-sum identities per Z-neighbourhood (0 on 3-sets; d_a.d_b = 2 - 2(u_a + u_b) on
  2-sets), uncovered pairs = G_t-orthogonal pairs (G_t = diag(1/3, 4t - 1), t = ||Pi_Z q||^2), and the over-coverage
  count DELTA-STAR: sum_{uncovered P}(1 - 2 w_P) >= 45 - 3|Z|; plus a tiny exact enumeration of bipartite patterns.
* K2. |A| = 10 and dim(S_A cap S_Y) = 2 force >= 8 rigid events in A and >= 12 events in both other contexts.
* T1-RIGID. In S18, t = 1 (i.e. dim(S_A cap S_Z) = 2) forces >= 3 rigid events in A.
* COR-OPEN (consequence). In every realization of (10,10,10), (10,10,11), (10,10,12), (10,11,11), every pair (A, Y)
  with |A| = 10 has S_A cap S_Y = C psi and EXACTLY NINE blocks with no sector on A's side: A' = span(u_1..u_9), and
  sum_j (kappa_j - 1/2)^2 = 1/4 - sigma_AY with sigma_AY in [0, 1/4]. Only this "nine-block regime" remains open.
  Also: any 10-event context of these partitions has <= 2 rigid events (Theorem 3.1 / Corollary 3.2).

## Claimed in round 2, NOT yet verified (a referee checks them in round 3; use with care and say so)

From d20/NOTES.md (claims D20-1 .. D20-9 in workflow_output.json):
* D20-1 (blow-up reduction): a (10,10,10) realization in d = 19 gives a positive (10,11,11) realization in d = 20 by
  blowing up a B-C edge (Prop 1.10). So excluding (10,11,11) in d = 20 is at least as hard as d_min = 20.
* D20-6 Lemma P (exact pairs): if Pi_Z E Pi_X = 0 then every X-Z edge has overlap 3 s_x s_z, all neighbourhood masses
  are 1/3, sum_z c_z |N_X(z)| = |X|/3, and |X| <= 11 forces three rigid events in X, hence (Theorem 3.1) >= 12 events
  in both other contexts. In every realization with <= 32 events, Pi_Z E Pi_X != 0 for every pair.
* D20-7 Corollary P2: at equality k = |X| - 8 in Theorem 3.53, (X, Z) is an exact pair. Hence two contexts with <= 11
  events each meet in dimension <= min - 9, and in (11,11,11) all pairwise intersections have dimension <= 2 (any d).
* D20-3 Lemma T (one-line tail), D20-4 Theorem A' ((10,11,11) in d = 20: every pair has nine blocks; eight common trine
  planes only in the open sub-case (i-gen)), D20-5 Theorem B' ((10,10,11) and (10,10,10) in d = 20: no eight common
  trine planes; every pair nine blocks; (A1, A2) has a one-dimensional joint complement J).
* D20-9: the spectral-moment example of exclusions/13 section 6 is wrong (fixed separately).
From dim19/NOTES.md:
* P1 (3-path coupling, any d): for x != x' in a context X, T_xx' = <g_x|Pi_Y Pi_Z + Pi_Z Pi_Y|g_x'> satisfies
  |T_xx' - (9/4) s_x s_x'| <= (9/4) sqrt(delta_x delta_x'), delta = 1/9 - c.
* M identity: V^* E^2 V = I/4 - (3/4) Y + Y^3 - (9/4) s s^T for the Gram matrix G = I + Y of all events (no Y^2 term);
  its information is only in the zero pattern of Y and Y^3.

## Dead ends already established (do not repeat)
* Trace-level identities (Lemma 1.4 slack, the three slack identities of Theorem 3.53, per-event identities, context
  budgets) cannot give a contradiction in d = 19: they are all satisfied by the projection model of exclusions/03 with
  any bases of probability 1/10 (dim19/NOTES.md entry 0). Any contradiction must use POINTWISE data: the zero pattern
  (non-edges are orthogonal), triangle-freeness, neighbourhood equations, positivity.
* Perturbation in sigma alone: the nine-block sigma = 0 sub-case is a 9-parameter family far from the trine normal
  form; the E-error budget is as large as the main terms. S18 is not a perturbative centre: the certified (10,11,29)
  has Omega with spectrum (0.24, 0.23, 0.19, 0.09, ...).
* Near-rigid Theorem 3.1 cannot close anything by itself: the certified (10,11,29) has a 10-context with all u in
  [0.064, 0.136] next to an 11-event context.
* Plain covering counts |Z| >= (45 - |U_Z|)/3 with budget/balance; global sums of c |N|.

## CACHING RULE (mandatory; replaces the one in CONTEXT2.md)
Your working folder is /home/user/threecontext/search/minimality_work/round3/<your-key>/ (inside the repository;
never run git: a background job commits and pushes this folder every few minutes). Keep a running log NOTES.md (or
VERDICTS.md for referees) there: after every significant step (lemma proved or refuted, numerical check, dead end,
new idea), append a short entry with the exact statement, status and proof or evidence. If the file already exists
when you start (an earlier session of the same task was cut off), read it first and continue from it. Write your
final structured report into it too before returning. Keep scripts small; no files above 1 MB.
