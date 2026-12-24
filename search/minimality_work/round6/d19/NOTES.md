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

## entry 6 (18:52): refinements of ORD (numerical guidance)
* sdp_class.py: refining Y, Z by neighbourhood classes (P_K psi, P_K x, P_K x' for K = 10, 01, 11) does not improve the constant:
  0.17766 for one missing order (also when N_Y(x) subset N_Y(x')); both orders missing gives exactly 1/9 (= contraction bound).
* sdp_multi.py: minimal total u for several bad pairs in one context: one 0.401; two disjoint 0.802 (decoupled); 2-star 0.617-0.647;
  3-star 0.787; cyclic triangle 0.795; transitive triangle 0.970; three disjoint 1.203.
* (11,11,14) has a missing ordered path with u + u' = 0.935, so "missing order => u+u' >= 1" is false for large contexts.
* NOW: use the budgets of the OTHER two contexts when all sizes are 10: 4 Pi_X E^2 Pi_X <= Pi_X - P for X = A, B, C
  (moment SDP on words in Pi_X, Pi_Y, Pi_Z applied to x, x'), for fixed (c, c').  Goal: missing order => u + u' > 1 in (10,10,10).

## entry 7 (18:54): budgets do not sharpen ORD; new plan: vertex cover of the bad graph
* sdp_budget.py: adding 4 Pi_K E^2 Pi_K <= Pi_K - P for K = X, Y, Z (levels 2 and 3 of the word hierarchy) does not change feasibility
  of a missing ordered path at u = u' = 0.22: DEAD END (operator-norm budgets on two events are not binding).
* PLAN (THEOREM GOOD8): bad graph on a 10-context: arcs i -> j if no path i-Y-Z-j.  Pair cost >= 2/5 (ORD), triangle cost >= 3/4 (to be
  certified: c1+c2+c3 <= 1/4 for cyclic and transitive triangles; numerics 0.795, 0.970).  With sum u = 1 and <= 2 rigid events:
  no 3 disjoint edges, no triangle + disjoint edge, no C5, no K4  =>  vertex cover number <= 2  =>  >= 8 pairwise good events.

## entry 8 (18:56): THEOREM GOOD8 (any d, any partition) [COMPUTER-ASSISTED: five exact certificates, cert_multi.py/.json]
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

## entry 9 (19:04): checks and three hand-proved inequalities (any realization)
* check_final.py: Z9 rank statement on all 68 orientations of test realizations with S_X+S_W = S_Y+S_W = C^d (0 failures); certificate identity
  <S,G> = mu - sum c - sum lam_arc <Pi_Y x_i|Pi_Z x_j> on 12600 samples to 2.4e-15; bad graphs of all 9/10/11-event contexts have cover <= 2;
  SIG identity on 200 random triples of 9-dim subspaces of C^18 to 6e-15.
* check_far.py (all PASS): FAR (K-mass of events at distance >= 3 from x is <= u_x; equality occurs), FAR2 (8 m_R m_S + m_R + m_S <= 1),
  COV, PINT (integrality inequality) -- proofs in the final report.
* Dichotomy from GOOD8: if the bad graph is not a star, it contains a triangle or two disjoint edges, so 3 or 4 events carry > 3/4 of sum u.
* NEXT: cost of a missing 2-path through Y only (<Pi_Y x|Pi_Y x'> = 0), for counting pairs covered by the ten blocks N_X(y).

# FINAL REPORT (round 6, direction d19; written 19:08-19:15)
STATUS: d = 19 is NOT excluded.  New: an explicit lower bound for all event probabilities (R6-MIN, d = 19: c > 1/326), a structure theorem for every 10-event context of an open partition (R6-GOOD8; in d = 19 it holds in all
three contexts), a nonvanishing/adjugate property special to d = 19 (R6-Z9), and sharp hand-proved inequalities (R6-FAR, R6-ORDFORM,
R6-PINT, R6-SIG).  Conventions: exclusions/13 (all probabilities positive, H = support graph, Eg = E g, D = Pi_Y - Pi_Z, m(.) = probability).

## R6-ORD, R6-GOOD8 [COMPUTER-ASSISTED, exact rational certificates; any d, any partition]
Definition. For x_i in a context X and the other contexts in the order (Y, Z), an ARC i -> j means: there is no path x_i - y - z - x_j
 (y in Y, z in Z).  Then <Pi_Y x_i|Pi_Z x_j> = sum_{y,z} <x_i|y><y|z><z|x_j> = 0.  Exchanging Y and Z reverses all arcs.
 {x_i, x_j} is BAD if i -> j or j -> i, otherwise GOOD.
R6-ORD: c_i + c_j < 8/45 + 6 s_i s_j Re<g_i|Pi_Y Pi_Z|g_j>; so a bad pair has u_i + u_j > 2/5.
R6-GOOD8(a): a 2-star of arcs (any orientation) has u-sum > 3/5; a triangle of arcs (any orientation) has u-sum > 3/4.
Proof of the bounds. Vectors psi, x_i^ = s_i g_i, Pi_Y x_i^, Pi_Z x_i^; G = real part of their Gram matrix (PSD, G_00 = 1).  Linear relations:
 <psi|x^> = <psi|Pi_Y x^> = <psi|Pi_Z x^> = <x^|x^> = c; <x_i^|x_j^> = 0; <x_i^|Pi x_j^> = <Pi x_i^|Pi x_j^>; <Pi_Y x_i^|Pi_Z x_i^> = 0
 (triangle-freeness); arcs: <Pi_Y x_i^|Pi_Z x_j^> = 0.  cert_multi.json / cert_path.json contain rational multipliers with
 S = mu E_00 - sum E_{x_i x_i} - sum lam_k A_k positive definite (exact LDL^T), mu = 8/45 (pair), 4/15 (chain i->j->k; out-star), 1/4
 (cyclic and transitive triangle).  So 0 < <S, G> = mu - sum c_i.  In-stars follow by exchanging Y and Z.
R6-GOOD8(b): Let |X| = 10.  Then the bad pairs of X have a vertex cover of at most two events: >= 8 events of X are pairwise good.
Proof. sum_X u = 1, u >= 0.  Three disjoint bad pairs: > 6/5.  A 2-star and a disjoint bad pair: > 3/5 + 2/5.  K4: adding the triangle bound over
 its four triangles gives 3 sum u > 3.  So none occurs.  Two disjoint bad pairs 12, 34: no bad pair leaves {1,2,3,4}, and some pair of these
 four is good, so the other two form a cover.  No two disjoint bad pairs: a star or a triangle, cover <= 2.
(c) Dichotomy: either the bad pairs form a star (nine events are pairwise good) or 3 or 4 events carry more than 3/4 of sum u = 1.
(d) A good pair has incomparable Y-neighbourhoods and incomparable Z-neighbourhoods: y in N_Y(x), z in N_Z(x'), y ~ z gives y not~ x', z not~ x.
(e) If x has one neighbour in Y or in Z, then u_x >= 16/25 (Prop 3.83(b)) and all pairs of X \ x are good (16/25 + 2/5 > 1).
Consequence for d = 19: for each ordered pair (X, Y) of contexts, >= 8 events of X have pairwise incomparable Y-neighbourhoods and are joined by
 3-paths in both orders.  (Before: only for aligned pairs, Thm 3.80, or when BOTH orders are missing, Lemma 3.72.)
Checks: check_ord.py, check_final.py (identities to 2.4e-15 on 20592 + 12600 samples; bad graphs of all test contexts with <= 11 events).
SDP optima (guidance): 0.4011, 0.6165/0.6473, 0.7948/0.9698, so 2/5 cannot be improved with these vectors; also not by neighbourhood classes
 (sdp_class.py) or by the budgets of the other contexts (sdp_budget.py).

## R6-ORDFORM [PROVED, any d]
v, v' in S_X, v perp v', m = <psi|v>, m' = <psi|v'> real, w = v - m psi, h = E w, D = Pi_Y - Pi_Z:
   <v|Pi_Y Pi_Z|v'> = (9/8) m m' + <h|h'>/2 - (<h|D w'> - <D w|h'>)/4.
Proof. S = Pi_Y + Pi_Z - 1: S^2 + D^2 = 1, SD + DS = 0, Pi_Y Pi_Z = (1+S+D)(1+S-D)/4 = (S + S^2 - SD)/2.  S psi = psi, D psi = 0, S w = h - w/2
 (F w = 3w/2 + h).  <w|S+S^2|w'> = <h|h'> - <w|w'>/4 with <w|w'> = -m m'.  From SD + DS = 0: <w|D|w'> = <h|Dw'> + <Dw|h'>, so
 <w|SD|w'> = (<h|Dw'> - <Dw|h'>)/2.  Add the psi part m m'. QED
Sets: X with 10 events, R, S disjoint subsets of X, no path r - Y - Z - s: 8 m(R)m(S) + m(R) + m(S) <= 1.
Proof. v = P_R psi, v' = P_S psi.  tr Pi_X E^2 Pi_X = sum u/4 = 1/4, so ||h||^2 <= ||w||^2/4 = m(1-m)/4; ||D|| <= 1.  So
 (9/8) m m' <= (1/8 + 1/4) sqrt(m(1-m)m'(1-m')), i.e. 9 m m' <= (1-m)(1-m'). QED
Checks: check_sets.py (3150 pairs of sets, 5e-16; the set bound on 1069 path-free pairs of all contexts, equality in H33's 12-event contexts).

## R6-FAR [PROVED, any realization]
(a) x an event, S a set of events of one context K (K = X allowed, x not in S), all at distance >= 3 from x in H: m(S) <= u_x = 1 - 9c_x.
 So sum_{x in X} m_K(far(x)) <= |X| - 9; two events at distance >= 3 have 9c + c' <= 1, c + 9c' <= 1, c + c' <= 1/5.
Proof. v = P_S psi, m = m(S).  <g_x|Pi_M|g_y> = 0 for all three contexts M and y in S, so 0 = <g_x|F|v> = (3/2) s_x m + <E g_x|v - m psi>;
 Cauchy-Schwarz with ||E g_x||^2 = u_x/4, ||v - m psi||^2 = m(1-m): 9 c_x m <= u_x (1-m), and 9c_x + u_x = 1. QED
(b) R in X, S in K, one of the two contexts with 10 events, all pairs at distance >= 3: 8 m(R)m(S) + m(R) + m(S) <= 1 (same proof with
 ||E v_R||^2 <= m(R)(1-m(R))/4).  In two 10-event contexts without rigid events m(R) > (|R|-1)/9, so 8(r-1)(s-1) + 9(r+s-2) < 81:
 no far 2x6, 3x4 blocks.
Checks: check_far.py (2397 (event, context) pairs, 255 non-empty far sets, equality occurs; set version on random sets).

## R6-Z9 [PROVED, d = 19]  (statement and proof: entries 2-3 above)
Z = Y_XY - Y_XW Y_WY = V_X^*(1 - Pi_W)V_Y has rank 9, kernels s_Y, s_X, adj Z = alpha s_Y s_X^T, alpha != 0: every 9x9 minor is nonzero; a zero
 block T x S (T, S non-empty) has |T| + |S| <= 9.  Checks: check_z9.py (synthetic d = 19), check_final.py (68 orientations, rank d - |W|).

## R6-PINT, R6-COV [PROVED, any two contexts A, B]
p_b = ||Pi_A g_b||^2, n_bb' = number of common A-neighbours, x_bb' = <g_b|Pi_A|g_b'>/(s_b s_b'), K4 = tr (B'A'B')^2 = sum kappa_j^4.
PINT: sum_{b != b'} c_b c_b' n_bb' = 1 + sum p_b^2 - 2 sum c_b p_b - K4 + sum_{b != b', n >= 1} c_b c_b' (|x_bb' - 1|^2 + n_bb' - 1).
 Proof: x = 0 where n = 0; sum c c'|x|^2 = 1 + K4 - sum p^2; sum c c' x = 1 - sum c p. QED
 Nine rigid events in A: x = n, p_b = 3c_b, K4 = 1/2, so 1/2 - 6 sum c_b^2 = sum c c' n(n-1) >= 0, sum c_b^2 <= 1/12, |B| >= 12 (new short proof of
 the counting step of Thm 1.2 / Lemma 3.54, stable under perturbation; margin -0.1 for |B| = 10).
COV: sum over ordered b != b' without common A-neighbour of c_b c_b' <= (16/9)[ tr(B'A'B' - B'/4)^2 - sum_b (p_b - 1/4 - 3c_b/4)^2 ].
 Proof: the matrix <g_b|B'A'B' - B'/4|g_b'> = <g_b|Pi_A|g_b'> - (3/4)s_b s_b' (b != b') has entry -(3/4)s_b s_b' on such pairs. QED
 In d = 19 the trace is sum t_j^2(1+t_j)^2, t_j = kappa_j - 1/2, sum t_j^2 = 1/4 - sigma_AB.

## R6-SIG [PROVED, d = 19]
sigma_BC = 1/4 - tr(E^2)/2 + (tr|S| + tr(S R_A))/2, S = B' + C' - 1, R_A = 2A' - 1 on W; so sigma_BC >= 1/4 - tr(E^2)/2, equality iff
 sign S = -R_A (then E = S + R_A/2 commutes with A').  So tr E^2 >= 1/2 - 2 min sigma and tr E^3 <= 3 min sigma.
Proof. S has eigenvalues +-kappa_j (nine blocks), so sigma = tr|S|/2 - tr S^2/2 - 2.  S = E - R_A/2, tr E = 0, t = tr A'E: tr S^2/2 = tr E^2/2 + 9/4 - t,
 tr(S R_A) = 2t - 9.  R_A is unitary, so |tr(S R_A)| <= tr|S|. QED  Check: 200 random triples, 6e-15.

## R6-MIN [PROVED; hand proof, last step one scalar evaluation]
Theorem. Let A be a 10-event context of a realization (all probabilities positive) whose other contexts B, C have at most 11 events each.  Then every
event of A has c > 1/1050; if |B| = |C| = 10, c > 1/326.  So in dimension 19 every event has probability > 1/326, and an event with a single neighbour
in some other context has 1/326 < c <= 1/25 (Prop 3.83(b)).   (Quantitative form of "nine rigid events force >= 12 events", Thm 1.2 / Lemma 3.54.)
Notation. a in A, c = c_a, eps = 9c = sum of u over A9 = A \ a (sum_A u = 1); P9 = projection on span A9, psi9 = P9 psi, |psi9|^2 = 1 - c.
 K in {B, C}, n_K = |K|; T_K = P9 Pi_K P9; for b in K: p_b = |P9 g_b|^2, k_b = |N(b) cap A9|, F_b = m(N(b) cap A9); for x in A9:
 f_K(x) = m(N_K(x)), g(x) = f_B(x) + f_C(x) = 2/3 + gam_x, d(x) = f_B(x) - f_C(x), h = E g_x, e_x = <g_x|E|g_x>; t = tr P9 E = sum_{A9} e_x.
Step 1 (integrality).  X_bb' = <g_b|P9|g_b'> vanishes if b, b' have no common neighbour in A9; n_bb' = number of common neighbours.
 0 <= sum_{b != b', n >= 1} (|X_bb' - s_b s_b'|^2 + (n_bb' - 1) c_b c_b') = sum_{b != b'} (|X|^2 - 2 s s' Re X + n c c'), and sum_{b,b'} |X|^2 = tr T_K^2,
 sum_{b,b'} s s' X = 1 - c, sum_{b,b'} n c c' = sum_{A9} f_K^2.  So  tr T_K^2 + sum_x f_K(x)^2 >= 2(1-c) + sum_b [(p_b - c_b)^2 + c_b^2 (k_b - 1)].   (1)
Step 2 (traces).  T_B + T_C = P9(F - Pi_A)P9 = P9/2 + (3/2)|psi9><psi9| + P9 E P9, T_B - T_C = P9 D P9.  So
 sum_K tr T_K^2 = 9/8 + (3/4)(1-c) + (9/8)(1-c)^2 + t/2 + (3/2) c e_a + tr(P9 E P9)^2/2 + tr(P9 D P9)^2/2 <= 3 - 3c + (9/8)c^2 + t/2 + (3/4)c + (5/8) eps:
 e_a <= 1/2; ||E P9||_F^2 = eps/4; and <w|D|w'> = <Ew|Dw'> + <Dw|Ew'> on S_A (R6-ORDFORM), so ||P9 D P9||_F <= 2 ||P9 E||_F = sqrt(eps).
Step 3 (A9-neighbourhoods).  Edge formula <g_b|g_x> = 3 s_x s_b + 2<g_b|h>, b ~ x.  With nu_K = P_{N_K(x)} psi: Pi_K g_x = 3 s_x nu_K + 2 P_{N_K(x)} h, and
 pairing with psi: f_K(x) = 1/3 - (2/(3s_x)) Re<nu_K|h>.  N_B(x) u N_C(x) is independent, so |nu_B +- nu_C|^2 = g, <psi|nu_B + nu_C> = g, <psi|nu_B - nu_C> = d,
 g <= 1; as h perp psi, |h|^2 = u_x/4:  gam^2 <= (u_x/9c_x) g(1-g) <= u_x/(4(1-u_x)),  d^2 <= (u_x/9c_x)(g - d^2), i.e. d^2 <= u_x g.  From
 3 s_x (nu_B + nu_C) = g_x/2 + (3/2)s_x psi + h - 2 P_N h:  gam = -(2/9c_x)[e_x/2 + u_x/4 - 2|P_N h|^2] <= (-e_x + u_x/2)/(1 - u_x).
 So sum_K sum_x f_K^2 = sum_x (g^2 + d^2)/2 <= 2 + (2/3)Gam + sum gam^2/2 + eps/3 + sum u gam/2,  Gam = sum_x gam_x.
Step 4 (K-events).  The edge formula and sum_{x in A} s_x <g_x|g_b> = s_b give p_b = 6c_b - y_b + r_b, y_b = 9 c_b F_b, r_b = 4 sum_{x ~ b, x in A9} |<g_x|E|g_b>|^2
 - 6 s_a s_b Re<g_a|g_b>; k_b >= 9F_b (c_x <= 1/9).  With q_b = y_b - r_b:  (p_b - c_b)^2 + c_b^2(k_b - 1) >= (q_b - 9c_b/2)^2 + (15/4)c_b^2 + c_b r_b.
 sum_b q_b = 3 + zeta_K - R_K, zeta_K = 9 sum_{A9} c_x f_K(x) - 3, R_K = sum r_b >= -6c, and sum c_b^2 >= 1/n_K, (3/2 - z)^2 >= 9/4 - 3z:
 sum_b[...] >= (6 - 3(zeta_K - R_K))/n_K + sum_b c_b r_b;   (2)   the left side is decreasing in n_K in the bound before linearising, so use n = max n_K, lam = 3/n.
 zeta_B + zeta_C = Gam - (2/3) eps - sum u gam.  sum_b c_b r_b >= -c/3 - s_a sqrt(p_K(a))/3, p_K(a) = |Pi_K g_a|^2 (c_b = 1/18 + (c_b - 1/18), |c_b - 1/18| <= 1/18,
 sum_b s_b Re<g_a|g_b> = s_a, Cauchy-Schwarz), and p_B(a) + p_C(a) = 1/2 + (3/2)c + e_a <= 1 + eps/6.
Step 5.  Summing (1) over K:   12/n - 1 <= t/2 + (2/3 + lam) Gam + (23/24) eps + (7/4)c + (9/8)c^2 + eps/(8(1-eps)) + |1/2 - lam| eps sqrt(eps/(1-eps))/2
   + (2/3) lam eps + (2/3)c + (sqrt2/3) sqrt(c) sqrt(1 + eps/6).
 With k = 2/3 + lam: t/2 + k Gam <= sum |e_x| (k/(1-eps) - 1/2) + (k/2) eps/(1-eps), and sum |e_x| <= sum sqrt(u_x(1-c_x))/2 <= sqrt((8+eps) eps)/2.
 The right side is increasing in eps; at c = 1/326, n = 10 it is < 1/5, and at c = 1/1050, n = 11 it is < 1/11.  Contradiction for smaller c. QED
Checks: check_min.py: every identity (<= 2.5e-14) and every inequality of steps 1-4 on the 90 (10-event context, removed event) cases of the test realizations.

## Dead ends (round 6, d19)
* Local moment SDP for a cross-degree-one event x (N_Y(x) = {y}) with a second X-neighbour x' of y: max (c_x + c_x') = 0.1506 > 1/9, no exclusion.
* Refining ORD by neighbourhood classes, or by the budgets 4 Pi_K E^2 Pi_K <= Pi_K - P of all contexts (word hierarchy, levels 2 and 3): no gain.
* "One missing ordered path => u + u' >= 1" is false: (11,11,14) has such pairs with u + u' = 0.935.
* Cross pairs: a missing path x - z - y (x, y not adjacent) costs only u_x + u_y >= 0.2 (this is R6-FAR), a missing x - z - x' - y only 0.123: too
  cheap for a statement like GOOD8 between contexts.
* A missing common Y-neighbour of x, x' costs only u + u' >= 0.056 (sdp_two.py; additive on stars, triangle 0.196, C5 0.269, K4 0.444).
* PINT cannot exclude cross-degree one directly: its first-order sensitivity to t = tr P9 E is 0.47, margin 0.2, so it only gives c_a > 1/326, while
  degree one allows c_a up to 1/25.
* Trace/variance identities, zero forcing on ker G (dimension 11), Bollobas set pairs for (N_B(a), N_B(N_C(a))): no contradiction in d = 19.

## Next ideas
1. Close the window 1/326 < c <= 1/25 for cross-degree one in d = 19: Step 2-4 of R6-MIN with the extra data N_B(a) = {b} (p_B(a) = c_a/c_b, u_b, R_K),
   keeping the dropped terms (4 sum e_b^2, tr(P9 D P9)^2 vs. t^2/8) -- a small SDP in the aggregated quantities instead of hand bounds.
2. PINT for all ten events (no removal): in the uniform profile c = 1/10, E small, both sides agree within about 2 percent; combine the six PINT
   inequalities of d = 19 with SIG (sigma >= 1/4 - tr E^2/2) and sum t_A = tr E^2 to exclude a region sigma near 1/4 (near-isoclinic, not nec. aligned).
3. GOOD8 in all three contexts plus the determinant property Z9: look for a contradiction for small cross degrees (2-element neighbourhoods).
4. GOOD8 for the 10-event context of (10,11,11) and (10,10,11) (it holds there too) in the seven-plane / rank-two analysis.

## Corrections and remarks
* R6-FAR(a) sharpens the known Corollary 3.4 (covering; exclusions/06): 9 c_x m <= u_x there, 9 c_x m <= u_x (1 - m), i.e. m <= u_x, here (equality occurs in the
  test realizations).  Only the set version (b) is new in kind.  Admissible far blocks in two 10-event contexts without rigid events:
  r = 1: s <= 9, r = 2: s <= 5, r = 3: s <= 3, r = 4, 5: s <= 2, r >= 6: s = 1.
* check_z9d.py: Z = Y on edges, Z = -Y_XW Y_WY on non-edges, Z = 0 on far pairs (106 pairs), errors <= 4.1e-15, on the 21 test realizations.
* R6-ORDFORM set bound: proved only for |X| = 10 (it needs ||E v_R||^2 <= m(R)(1 - m(R))/4, which follows from tr Pi_X E^2 Pi_X = 1/4).
* R6-MIN uses only the statements quoted in it; the final scalar evaluation: right side minus left side is -3.9e-4 (n = 10, c = 1/326) and -4.2e-4
  (n = 11, c = 1/1050), 40 digits, right side increasing in eps (every term is).
END of work: 19:15 UTC.  Final answer returned through StructuredOutput.
