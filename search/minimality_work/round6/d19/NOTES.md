# Round 6, direction d19 (dimension 19) -- running log

START: 2026-12-24 17:51:07 UTC
DEADLINE: 2026-12-24 19:01:07 UTC (70 min working time)

## Log
- 17:51 started; reading CONTEXT2-6, exclusions/13, d19 logs.
- 18:1x read CONTEXT2-6, exclusions/13 (3.53, 3.59-3.62, 3.73-3.74, 3.82-3.83, Sec 9), exclusions/03 (3.5-3.10),
  round2/3/4 dim19 NOTES, round5 seven (SEV-*). No earlier d19 log in round6.

## entry 1: candidate d = 19 structure (to be proved/checked)
Z-MATRIX. For contexts X, Y with third context W put Z^W_XY := Y_XY - Y_XW Y_WY = V_X^*(1 - Pi_W) V_Y (10x10).
Claim: in d = 19, rank Z^W_XY = 9, Z s_Y = 0, Z^* s_X = 0, hence (cofactor argument, s > 0) EVERY 9x9 minor of Z is
nonzero; so a zero block T x S of Z (T, S nonempty) has |T| + |S| <= 9 (one less than the FK bound for Y_XY).
Z_xy = Y_xy on X-Y edges, = -<g_x|Pi_W|g_y> on non-edges; Z_xy = 0 exactly when x, y are non-adjacent and have no
common W-neighbour.  => the X-Y "distance <= 2 through W" pattern is fully indecomposable.
(Consequence of GLOBAL-ID's vanishing last term; combinatorial form new?)

## entry 2 (18:12): Z9 proved and checked [PROVED, d = 19; check_z9.py]
STATEMENT (Z9). Realization in d = 19 (contexts (10,10,10), all c > 0). For an ordering (X, Y; W) of the three contexts
put Z := Z^W_XY := Y_XY - Y_XW Y_WY = V_X^*(1 - Pi_W)V_Y (X x Y). Then
 (a) Z s_Y = 0, Z^* s_X = 0 and rank Z = 9;
 (b) adj(Z) = alpha s_Y s_X^T with alpha != 0, so every 9x9 minor det Z[X\x, Y\y] = +-alpha s_x s_y is non-zero;
 (c) if T subset X, S subset Y are nonempty and Z[T, S] = 0 then |T| + |S| <= 9;
 (d) Z_xy = Y_xy on X-Y edges and Z_xy = -<g_x|Pi_W|g_y> = -sum_{w in N_W(x) cap N_W(y)} Y_xw Y_wy on non-edges; in
     particular Z_xy = 0 whenever x !~ y and N_W(x) cap N_W(y) = {}.  Hence: if T x S has no X-Y edge and
     N_W(T) cap N_W(S) = {} (T, S nonempty) then |T| + |S| <= 9; equivalently, for every nonempty T subset X,
     N_Y(T) u N_Y(N_W(T)) = Y or |N_Y(T) u N_Y(N_W(T))| >= |T| + 1.  (FK for the invertible Y_XY gives only <= 10.)
PROOF. (a) Y_XY s_Y = s_X (rows: <g_x|Pi_Y psi> = s_x), Y_WY s_Y = s_W, Y_XW s_W = s_X, so Z s_Y = 0; likewise Z^* s_X = 0.
 Z = R_X^* R_Y with r_x = (1 - Pi_W)g_x. S_X + S_W = C^19 and S_X cap S_W = C psi (Thm 1.6, Cor 1.5, Cor 3.56(3)), so
 (1 - Pi_W)S_X = (S_X + S_W) - S_W = S_W^perp, of dimension 9; likewise (1 - Pi_W)S_Y = S_W^perp. So R_X, R_Y: C^10 -> S_W^perp
 are onto, and Z = R_X^* R_Y has rank = rank of the restriction of R_X^* to range R_Y = S_W^perp, where R_X^* is injective
 (its kernel is (range R_X)^perp cap S_W^perp = 0). So rank Z = 9.
 (b) For an n x n matrix of rank n - 1, adj(Z) has rank one and Z adj(Z) = adj(Z) Z = det(Z) I = 0, so its columns are in
 ker Z = C s_Y and its rows in the left kernel C s_X^T; adj(Z) != 0 since some (n-1)-minor of a rank n-1 matrix is non-zero.
 So adj(Z) = alpha s_Y s_X^T, alpha != 0, and all entries of s are > 0.
 (c) Take x in X \ T, y in Y \ S (|T|, |S| <= 9 since a 10 x |S| zero block would contradict rank 9 with... more simply:
 if |T| = 10 then Z[X, S] = 0 gives Z e_y = 0 for y in S, but ker Z = C s_Y has no vector supported on S unless S = Y,
 and Z = 0 is impossible). Z[X\x, Y\y] is invertible by (b) and contains the zero block T x S; a p x q zero block in an
 invertible m x m matrix has p + q <= m (its p independent rows live in m - q columns). So |T| + |S| <= 9.
 (d) <g_x|Pi_W|g_y> = sum_w Y_xw Y_wy; on an edge x ~ y every term vanishes (a w adjacent to both closes a triangle);
 on a non-edge Y_xy = 0. QED
Remark. In d >= 20 rank Z <= 9 still holds (when the intersections are C psi) and is generic, but is not forced: the two
 9-dim spaces (1 - Pi_W)S_X, (1 - Pi_W)S_Y of S_W^perp need not pair non-degenerately. (a)-(b) are equivalent to the vanishing
 of the last term of GLOBAL-ID (Sec 9 of exclusions/13); (c)-(d) are its combinatorial consequences.
CHECKS (check_z9.py): 12 synthetic d = 19 models (three generic 10-dim subspaces containing psi, random orthonormal bases
 with prescribed positive psi-overlaps, 4 real, 8 complex), all 6 orientations: Z = Y_XY - Y_XW Y_WY to 3e-16, 10th
 singular value <= 4.4e-16, 9th >= 1.3e-3, |Z s| <= 3.8e-16, adj(Z) = alpha s s^T to 9e-14 (relative), min |9x9 minor| > 0,
 GLOBAL-ID to 8.5e-13. Control d = 20: GLOBAL-ID fails (0.125).  (The zero-pattern statement (d) uses triangle-freeness:
 checked on test realizations below.)
- 18:35 RESUMED after an external pause (18:09 -> 18:35 not counted). Working time used so far: 18 min.
  NEW DEADLINE: 19:27 UTC.

## entry 3 (18:5x): plan after re-reading: ORDERED 3-PATHS (any d), then degree-one events
Identity (to check): with S = Pi_B + Pi_C - 1, D = Pi_B - Pi_C on W, w = g_a - s_a psi, h = E g_a, v = D w (same with '),
 X_aa' := <g_a|Pi_B Pi_C|g_a'> = (9/8)s_a s_a' + (1/2)<h|h'> - (1/4)(<h|v'> - <v|h'>)   (a != a' in A).
So |X_aa' - (9/8) s s'| <= (1/8)[sqrt(u u') + sqrt(u)|v'| + sqrt(u')|v|], |v|^2 = (3/4)(1-c) + <w|E|w> - u/4.
At c = c' = 1/10 this forces X_aa' != 0: for EVERY ORDERED pair there is a path a-B-C-a' in this order, hence
N_B(a) is not contained in N_B(a') (Sperner property; so far known only for aligned pairs, 3.80).
Target: (i) exact region of (c, c') by a 7-vector SDP + analytic certificate; (ii) degree-one event a (N_B(a) = {b}), a' in N_A(b):
X_aa' = 0 automatically; show c_a + c_a' < 1/9, contradicting sum_A u = 1 => NO CROSS-DEGREE-ONE EVENT IN A 10-CONTEXT (any d).
Idea recorded also: d = 19 relation sigma_BC = 1/4 - tr E^2/2 + (1/2)(tr|S| + tr(S R_A)) >= 1/4 - tr E^2/2 (E vs R_A = 2A'-1).

## entry 4 (18:50): numerical outcome of the local SDPs (sdp_deg1.py, sdp_path.py)
* degree-one target (ii): the 9-vector local SDP does NOT exclude it (x' may be rigid next to a degree-one x):
  max(c_x + c_x') = 0.1506 > 1/9.  DEAD END at this locality.
* ordered paths (i): 7-vector SDP.  If there is no path x-Y-Z-x' (this order) then c_x + c_x' <= 0.17766, i.e.
  u_x + u_x' >= 0.4011 (symmetric optimum u = u' = 0.2005; extreme u -> 0 forces u' >= 0.57).  Any dimension, any sizes.
  => TARGET THEOREM: u_x + u_x' >= 2/5 for such a pair (exact rational dual certificate), so in a 10-event context
  (sum u = 1) at most two disjoint pairs miss an ordered path; all events with u < 1/5 are pairwise "good":
  incomparable Y-neighbourhoods and incomparable Z-neighbourhoods.
* next: cross version for x in X, y in Y non-adjacent: path x-y'-z-y; would give N_Z(y) not in N_Z(x): the 20 Z-neighbourhoods
  of X u Y form an antichain (up to exceptional events).

## entry 5 (18:52): THEOREM ORD (ordered 3-paths) [COMPUTER-ASSISTED, exact certificate; any d, any partition]
Let x != x' be events of one context X, Y and Z the other two, in this order. Then
   c_x + c_x' <= 8/45 + 6 s_x s_x' Re<g_x|Pi_Y Pi_Z|g_x'>.                                            (ORD)
In particular, if there is no path x - y - z - x' with y in Y, z in Z, then c_x + c_x' <= 8/45, i.e. u_x + u_x' >= 2/5.
PROOF. x^ = s_x g_x etc. Real part G of the Gram matrix of (psi, x^, x'^, Pi_Y x^, Pi_Z x^, Pi_Y x'^, Pi_Z x'^): PSD, G00 = 1, and
 17 linear relations: <psi|x^> = |x^|^2 = c_x (2), x^ perp x'^ (1), <psi|Pi x^> = c_x (4), <x^|Pi x^> = |Pi x^|^2 (4),
 <x^|Pi x'^> = <Pi x^|x'^> = <Pi x^|Pi x'^> (4), <Pi_Y x^|Pi_Z x^> = 0 and the same for x' (2, triangle-freeness).
 cert_path.json gives rational multipliers lam_1..lam_17 and lam_18 = -6 (for the entry <Pi_Y x^|Pi_Z x'^>) such that
 S = (8/45)E_00 - E_11 - E_22 - sum lam_k A_k is positive definite (cert_path.py, exact LDL^T, 7 positive pivots). So
 0 <= <S, G> = 8/45 - c_x - c_x' + 6 Re<Pi_Y x^|Pi_Z x'^>. QED   (SDP optimum: 0.17766 < 8/45 = 0.17778.)
CHECK (check_ord.py): 21 test realizations, 20592 ordered pairs: <S,G> = slack to 2.4e-15; min slack 0.0378 >= 0; closed formula
 X_xx' = (9/8)ss' + <h|h'>/2 - (<h|v'> - <v|h'>)/4 to 1.1e-15; 138 ordered pairs without a path, all with u + u' >= 0.935.
COROLLARIES (10-event context A of an open partition, positive realization): "bad" pair = some ordered path missing (4 orders).
 (i) bad pairs satisfy u + u' >= 2/5; sum_A u = 1, so at most two disjoint bad pairs; at most 4 events have u >= 1/5 (five would make
     the other five rigid, Cor 3.2 / <= 2 rigid in (10,11,11)), and the >= 6 events with u < 1/5 are pairwise good.
 (ii) good pair => N_Y(a) not in N_Y(a'), N_Z(a) not in N_Z(a') (both ways): for y in N_Y(a), z in N_Z(a'), y ~ z gives y not~ a'.
NEXT: strengthen with the neighbourhood classes (Y10, Y01, Y11, Y00): hypothesis N_Y(x) perp N_Z(x') as subspaces.

## entry 6 (18:56): refinements of ORD (numerical guidance)
* sdp_class.py: refining Y, Z by neighbourhood classes (P_K psi, P_K x, P_K x' for K = 10, 01, 11) does not improve the constant:
  0.17766 for one missing order (also when N_Y(x) subset N_Y(x')); both orders missing gives exactly 1/9 (= contraction bound).
* sdp_multi.py: minimal total u for several bad pairs in one context: one 0.401; two disjoint 0.802 (decoupled); 2-star 0.617-0.647;
  3-star 0.787; cyclic triangle 0.795; transitive triangle 0.970; three disjoint 1.203.
* (11,11,14) has a missing ordered path with u + u' = 0.935, so "missing order => u+u' >= 1" is false for large contexts.
* NOW: use the budgets of the OTHER two contexts when all sizes are 10: 4 Pi_X E^2 Pi_X <= Pi_X - P for X = A, B, C
  (moment SDP on words in Pi_X, Pi_Y, Pi_Z applied to x, x'), for fixed (c, c').  Goal: missing order => u + u' > 1 in (10,10,10).

## entry 7 (18:58): budgets do not sharpen ORD; new plan: vertex cover of the bad graph
* sdp_budget.py: adding 4 Pi_K E^2 Pi_K <= Pi_K - P for K = X, Y, Z (levels 2 and 3 of the word hierarchy) does not change feasibility
  of a missing ordered path at u = u' = 0.22: DEAD END (operator-norm budgets on two events are not binding).
* PLAN (THEOREM GOOD8): bad graph on a 10-context: arcs i -> j if no path i-Y-Z-j.  Pair cost >= 2/5 (ORD), triangle cost >= 3/4 (to be
  certified: c1+c2+c3 <= 1/4 for cyclic and transitive triangles; numerics 0.795, 0.970).  With sum u = 1 and <= 2 rigid events:
  no 3 disjoint edges, no triangle + disjoint edge, no C5, no K4  =>  vertex cover number <= 2  =>  >= 8 pairwise good events.

## entry 8 (19:03): THEOREM GOOD8 (any d, any partition) [COMPUTER-ASSISTED: five exact certificates, cert_multi.py/.json]
For a 10-event context A (positive realization, other contexts Y, Z) call {a, a'} GOOD if both ordered paths a - Y - Z - a' and
a' - Y - Z - a exist (y in N_Y(a), z in N_Z(a'), y ~ z; and conversely).  Then there is a set of at most TWO events of A outside which
every two events are good; in particular >= 8 events of A have pairwise incomparable Y-neighbourhoods and pairwise incomparable
Z-neighbourhoods.  If A has an event a with one neighbour in Y (or Z), all pairs of A \ a are good.
CERTIFICATES (arc i -> j: no path x_i - Y - Z - x_j; S positive definite, exact LDL^T, so the inequalities are strict):
  pair: c1 + c2 < 8/45 (u-sum > 2/5);  2-star (chain i->j->k, or out-star j->i, j->k): c-sum < 4/15 (u-sum > 3/5);
  triangle (cyclic or transitive): c-sum < 1/4 (u-sum > 3/4).
PROOF. Exchanging the names of Y and Z reverses every arc, so the in-star follows from the out-star.  Let B be the graph of bad pairs;
 sum_A u = 1, u >= 0.  (1) Three disjoint bad pairs: u-sum > 6/5.  (2) a 2-star and a bad pair disjoint from it: > 3/5 + 2/5 = 1.
 (3) K4: summing the triangle bound over its 4 triangles, 3 sum u > 4 * 3/4 = 3.  So none of these occurs.  Matching number <= 2 by (1).
 If it is 2, with disjoint edges 12, 34: by (2) no edge leaves {1,2,3,4} (15 gives the star {1;2,5} disjoint from 34), so B lives on 4
 vertices and is not K4 (3): vertex cover <= 2.  If it is <= 1, B is a star or a triangle: vertex cover <= 2.  Off the cover all
 pairs are good; and y in N_Y(a), z in N_Z(a') with y ~ z gives y not~ a', z not~ a, so N_Y(a) not in N_Y(a'), N_Z(a') not in N_Z(a).
 If N_Y(a) = {y}, then u_a >= 16/25 (Prop 3.83(b)), and a bad pair in A \ a would give sum u > 16/25 + 2/5 > 1. QED
Numerics (sdp_multi.py, star.py, p4.py): optimal costs: 0.4011; chain 0.6165, out-star 0.6473; triangles 0.795 / 0.970; K4 >= 1.455;
 P4 0.934-0.967 (so P4 is not excluded); star with m leaves 0.787, 0.867, 0.916, 0.948, 0.971, 0.987 for m = 3..8.

## entry 9 (19:06): checks and three hand-proved inequalities (any realization)
* check_final.py: Z9 rank statement on all 68 orientations of test realizations with S_X+S_W = S_Y+S_W = C^d (0 failures); certificate identity
  <S,G> = mu - sum c - sum lam_arc <Pi_Y x_i|Pi_Z x_j> on 12600 samples to 2.4e-15; bad graphs of all 9/10/11-event contexts have cover <= 2;
  SIG identity on 200 random triples of 9-dim subspaces of C^18 to 6e-15.
* check_far.py (all PASS): FAR (K-mass of events at distance >= 3 from x is <= u_x; equality occurs), FAR2 (8 m_R m_S + m_R + m_S <= 1),
  COV, PINT (integrality inequality) -- proofs in the final report.
* Dichotomy from GOOD8: if the bad graph is not a star, it contains a triangle or two disjoint edges, so 3 or 4 events carry > 3/4 of sum u.
* NEXT: cost of a missing 2-path through Y only (<Pi_Y x|Pi_Y x'> = 0), for counting pairs covered by the ten blocks N_X(y).
