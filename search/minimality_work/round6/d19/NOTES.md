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
