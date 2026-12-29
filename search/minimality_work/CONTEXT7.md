# Round-7 briefing (read after CONTEXT2.md - CONTEXT6.md, which it extends)

In the repository now (exclusions/13-pair-reduction.md):
* Section 6 (3.63-3.72) and Section 7 "Sub-cases of the nine-block regime", statements 3.73-3.88. New since round 6:
  - 3.84: half-cosines (general: S_X cap S_Y = C psi, |X|, |Y| >= 10, cosine 1/2 of multiplicity >= |X| - 2 => (T2)
    of Lemma 3.68 with one line, D-graph disconnected, some X-Y degree >= 4); the pair (B, C) of the seven-plane case:
    one-line form with 0 < nu_BC < 1, common C-neighbours (r_b-classes, K = 3/(4 nu_BC - 1)), edges, the row identity
    (RI) for any realization, reality in d = 19.
  - 3.85: in the rank-one seven-plane case of (10,10,x), x <= 12, some B-C degree is >= 4.
  - 3.86: the eight-plane tail in (10,11,11) (u_y formula, Gram matrix of Y, kernel, columns/rows, degree bounds
    rho_n, phases, local identity).
  - 3.87, 3.88: aligned pairs (cross pairs, zero blocks); mixed profiles excluded for |Z| = 10, for (11,11) with
    m in {1, 2, 7, 8} and for (10,12) with m in {7, 8}.
* Section 9 has bullets for GLOBAL-ID, PARSEVAL, MERGEQ, NOGO and the compressed identity for Pi_Z E + E Pi_Z (SEV-GD).
* Cite all of these by number. Next free statement number: 3.89.

Round-6 claims with proofs: round6/round6_results.json (keys "attack:<key>"), running logs round6/<key>/NOTES.md,
referee reports round6/verify-<key>/VERDICTS.md (keys seven2, rank2, connect8, d19). Everything listed below as
verified has been re-derived by an independent referee (fixes as stated); it is NOT yet in exclusions/13.

## seven2 (rank one, seven planes; verified, one citation fix)
* S2-BUDGET (any realization, any two contexts X, Y): D_x = 2Re<g_x|Pi_Y E|g_x> - 4||Pi_Y E g_x||^2 satisfies
  3c_x(1 - 3f) = D_x + 4 sum_{y !~ x} |<g_y|E g_x>|^2 and D_x <= 2c_x(1-3f)/(1-f); P_XY = -sum_x D_x
  = 4tr(Pi_X E Pi_Y E) - 2Re tr(Pi_X Pi_Y E) = P_YX; sum_x c_x/(1 - f_Y(x)) <= 3/2 + P_XY/4; for |Y| = 10 also
  sum_x c_x 6xi_x/(6 - xi_x) <= P_XY with xi_x = n_x - 3 - U_x.
* S2-SHAPE (closed forms P_AB, P_AC, P_BC in the rank-one seven-plane case), S2-ZDISC (the graph
  Z = {conj(r_b) r_b'' = -K} on B contains D_C^B, is disconnected, components classified; FIX: S_B cap S_C = C psi
  comes from Cor 3.56(1) applied to B and A, for every x in {10,11,12}), S2-SPARSE (nu_BC <= 1/2 => D_C^B has <= 8
  edges), S2-DEG-C (all C-events with <= 3 B-neighbours => nu_BC > nu_*(x): 0.777, 0.658, 7/12 for x = 10, 11, 12),
  S2-DEG34 (two 10-contexts with degrees in {3,4}: counting with P_XY). S2-LP (type LPs) is a dead end.

## rank2 (rank two; hand proofs verified, branch and bound independently re-run)
* RK2-ID (rank-two calculus with seven planes), RK2-HALF (general: for w in ker E cap X', span(w, (Pi_Y - Pi_Z)w)
  reduces Pi_Y, Pi_Z, which act there as rank-one projectors onto unit vectors at <y|z> = -1/2; so (Y', Z') has the
  cosine 1/2 with multiplicity >= dim(ker E cap X')), RK2-RED (trichotomy for r = 2, n_t = 7), RK2-DUAL (general:
  tr|Y_X| >= (3/4)(1 - def), def = max over D_X-independent I of c(I) - c(N_D(I)); Y_X = Pi_W Pi_X Pi_W - Pi_W/4 -
  (3/4)P has eigenvalues kappa_j^2 - 1/4), RK2-DEG+ (general, open partitions: all A-X degrees <= 3 in both
  directions => tr|Y_X| > 7/12), RK2-D5, RK2-POLAR, RK2-56 (r = 2, any n_t).
* Computer-assisted (double-precision branch and bound with explicit error bounds; re-run with the referee's own
  C++ code): RK2-TAIL3 (the three tail numbers D_AB, D_AC, D_BC are not all >= 7/12; the referee also closed it
  with 0.55), RK2-TAIL2, RK2-TAILSUM (sum <= 1.86). Consequences RK2-DEG3 (every positive (10,10,x), x <= 12, with
  seven common trine planes, r = 1 or 2, has an event with >= 4 neighbours in another context), RK2-D5C, RK2-DEF
  (some pair has weighted Hall deficiency > 2/9). Final verdicts on these three: see verify-rank2/VERDICTS.md.
* Conjecture RK2-56DEG; numerical RK2-NUM (max-min of the three tail numbers about 0.527; sup of the sum 7/4).

## connect8 (eight planes in (10,11,11); verified, one fix)
* C8-RAYS: for nu_X <= 1/2, D_X is empty or one star plus isolated vertices (<= 5 edges; empty for 1/7 < nu_X <
  1/3); as nu_Y + nu_Z <= 1, at least one of D_Y, D_Z is never connected (neither if A has a rigid event). So
  "D_Y or D_Z connected" (Theorem 3.76(c)) can only work for a context with nu_X > 1/2.
* C8-FIFTY: omega_X = nu_X + kappa_X^2 = 4||Pi_X E l||^2 > 1/50 for every 11-event context X (exact
  re-certification; the method cannot pass 1/48); max(nu_Y, nu_Z) > 1/250.
* C8-RPM, C8-TWO, C8-COVER, C8-WIDE, C8-RIGID, C8-BUDGET, C8-TS, C8-UNC, C8-NEG, C8-S: correct.
  C8-KAPPA: FIX: drop "equalities iff d = 20" (equality for Y also occurs with dim R = 4).
* Conditional (hypothesis (PM') or real positive overlaps): C8-PMSUM, C8-THREE. (PM) is NOT automatic: it fails in
  genuine (10,12,13) realizations for arbitrarily small nu_X > 0 (C8-PM-AUTO refuted, strengthened by the referee).
* Conjecture C8-PAIR (no (10,11) pair has the eight-plane pair structure); C8-CONN dead end.

## d19 (verified, two fixes)
* R6-MIN: in a 10-context whose other contexts have <= 11 events each, every c > 1/1050; c > 1/326 if both have
  10 (so in d = 19). Degree-one events in d = 19 have 1/326 < c <= 1/25.
* R6-ORD (computer-assisted, exact certificate; any d): c_x + c_x' < 8/45 + 6 s_x s_x' Re<g_x|Pi_Y Pi_Z|g_x'>; a
  missing ordered 3-path x-Y-Z-x' gives u_x + u_x' > 2/5.
* R6-GOOD8 (computer-assisted, five exact certificates; any d): in a 10-context at most two events cover all
  "bad" pairs (a pair is good if both ordered 3-paths exist); good pairs have incomparable neighbourhoods.
* R6-Z9 (d = 19): Z = V_X^*(1 - Pi_W)V_Y has rank 9 with adjugate alpha s_Y s_X^T; zero blocks T x S have
  |T| + |S| <= 9. FIX: the side remark "equivalent to the vanishing of the last term of the global identity" is
  wrong; only "follow from".
* R6-ORDFORM, R6-PINT (with COV; second proof of |B| >= 12 next to nine rigid events), R6-SIG (d = 19:
  sigma_BC >= 1/4 - tr(E^2)/2): correct. R6-FAR: FIX in (b): the count holds for r <= 9 (R = X is impossible);
  table r = 1: s <= 9; 2: 5; 3: 3; 4, 5: 2; 6..9: 1.
* R6-REF1 refuted; R6-NUM numerical (local SDP values).

## Open after round 6
* Seven planes (r = 1 or 2, n_t = 7) in (10,10,x): some cross-degree >= 4 and some pair with Hall deficiency
  > 2/9 (more with the 0.55 threshold); rank one also needs a B-C degree >= 4 (Cor 3.85, S2-DEG-C).
* r = 2 with n_t in {5, 6}: only RK2-56; r >= 3: essentially untouched (the bulk of the nine-block regime).
* Eight planes in (10,11,11): C8-RAYS blocks connectivity for one context; C8-PAIR open.
* d = 19: no exclusion; degree-one window 1/326 < c <= 1/25 open.
* Aligned: (11,11) with m = 3..6, (10,12) with m = 1..6, non-mixed profiles outside the boxes of Theorem 3.81.
* Conjecture 3.58 (two contexts have >= 21 events).

## Caching and time rules (as before, with round7)
* Working folder: /home/user/threecontext/search/minimality_work/round7/<your-key>/. Never run git; a background job
  commits it every 10 minutes, small *.log files included.
* Running log NOTES.md (VERDICTS.md for referees): append after every significant step, at least every 15-20
  minutes. If it already exists when you start, read it and continue from it.
* Small scripts, OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1, foreground commands under 2 minutes; split longer
  computations.
* Your deadline counts from when you start. Run `date -u` first; write the start time and deadline at the top of
  your log. At the deadline stop, write the final report into the log and return it.
* Sessions can be paused externally (usage limits). If you notice a long gap, count only working time.
