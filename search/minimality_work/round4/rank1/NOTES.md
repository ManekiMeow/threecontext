# Round 4, direction rank1: low-rank E on a ten-event context (exclude rank-one Omega)

Setting: A a 10-event context of a positive realization of (10,10,10), (10,10,11), (10,10,12) or (10,11,11), any d;
Y, Z the other two contexts. Omega = 4 E Pi_A E, r = rank Omega = rank(E|S_A). Rank one: E g = <l|g> h on S_A,
l unit in A' = S_A - psi, h = E l, ||h|| = 1/2 (tr Omega = 4||h||^2 = 1), lam_a := <l|g_a>, |lam_a|^2 = u_a = 1 - 9c_a.
U := ker E cap A' = A' - Cl (dim 8).

## entry 0 (11:20 UTC) start; read CONTEXT2-4, exclusions/13, frame entry 6, twoten NT/TRINE, d20 Lemma T / (i-gen).

## entry 1 (11:22 UTC) rank-one identities (PROVED, derivations below; numerical checks: entry 2)
(R1) For u in U: (Pi_Y + Pi_Z) u = u/2; p_u := (Pi_Y - Pi_Z) u lies in the 3/2-eigenspace of Pi_Y + Pi_Z, ||p_u||^2 =
     (3/4)||u||^2, p_u perp U, psi; <u'|Pi_Y|u> = <u'|Pi_Z|u> = <u'|u>/4 (u, u' in U); span(u, p_u) is invariant under
     Pi_Y, Pi_Z, which are two lines there at 60 degrees, each at 60 degrees to u ("near-trine plane").
     [= frame entry 6 (i); proof: Eu = (Pi_Y + Pi_Z - 1/2)u = 0; (Pi_Y+Pi_Z-1)^2 + (Pi_Y-Pi_Z)^2 = 1, anticommute.]
(R2) TRIPLE PRODUCT: <l|Pi_Y Pi_Z|l> = 0, i.e. Pi_Y l perp Pi_Z l.  More generally for rank r with ONB l_1..l_r of
     A' - U: sum_i <l_i|Pi_Y Pi_Z|l_i> = (1 - r)/8.
     Proof: tr(Pi_A Pi_Y Pi_Z) = sum_a <Pi_Y g_a|Pi_Z g_a> = 0 (triangle-free). In an ONB of S_A: psi gives 1; u in U:
     <Pi_Y u|Pi_Z u> = <u/4 + p/2 | u/4 - p/2> = 1/16 - 3/16 = -1/8 (p perp u). So 1 - (9-r)/8 + sum_i <..> = 0.
(R3) kappa_X := P_U (Pi_X - Pi_W) l  (X in {Y,Z}, W the other; kappa_W = -kappa_X).  Then
     P_U Pi_X l = kappa_X/2,  Pi_A Pi_X Pi_A = P + P_U/4 + nu_X l l^* + (kappa_X l^* + l kappa_X^*)/2,  nu_X = ||Pi_X l||^2,
     and P_U (2 Pi_X h) = kappa_X, <l|2 Pi_X h> = nu_X (real).
     Proof: <u|Pi_X l> = <Pi_X u|l> = <u/4 + p_u/2|l> = <p_u|l>/2 = <u|(Pi_X - Pi_W) l>/2 for u in U, l perp U.
     2 Pi_X h = 2 Pi_X E l = Pi_X l + 2 Pi_X Pi_W l (E l = (Pi_X + Pi_W - 1/2) l since Pi_A l = l, P l = 0);
     <u|Pi_X Pi_W l> = <Pi_W Pi_X u|l> = <-u/8 + p_u/4|l> = <p_u|l>/4, so <u|2Pi_X h> = <p_u|l> = <u|kappa_X>;
     <l|2Pi_X h> = nu_X + 2<l|Pi_X Pi_W|l> = nu_X by (R2).
(R4) kappa_X = 0 iff every u in U has Pi_A p_u in C l with <l|p_u> = 0, i.e. iff U0 = U (eight common trine planes).
     With exactly seven planes (U0 = U - Cm, m unit): kappa_X = k_X m, k_X = <m|(Pi_X - Pi_W) l> = <p_m|l> != 0.
(R5) ROW / COLUMN FORMULAS (rank one, any number of planes).  phi_x := <2 Pi_X h|g_x> = 2<h|g_x>, v1 := Pi_X l,
     v2 := 2 Pi_X h = v1 + w_X, w_X := 2 Pi_X Pi_W l (w_X perp v1 by (R2)).  Edge formula <g_a|g_x> = 3 s_a s_x + conj(lam_a) phi_x.
     row:  3 c_a (1 - 3 f_X(a)) = |lam_a|^2 (nu_X - sum_{x in N_X(a)} |phi_x|^2) + lam_a <g_a|kappa_X>      (a in A)
     col:  3 c_x (1 - 3 f_A(x)) = <v2|g_x><g_x|v1> - |phi_x|^2 sum_{a in N_A(x)} |lam_a|^2                (x in X)
     Proof: expand psi and v2 = sum_x conj(phi_x) g_x in X (row), psi and l = sum_a conj(lam_a) g_a in A (col);
     <g_a|v2> = <Pi_A g_a|v2> = conj(lam_a) nu_X + <g_a|kappa_X> by (R3).
     Gram (from R3): a != a' with N_X(a) cap N_X(a') empty:
       0 = (3/4) s_a s_a' + (nu_X - 1/4) conj(lam_a) lam_a' + (1/2)(<g_a|kappa_X> lam_a' + conj(lam_a) <kappa_X|g_a'>).
(R6) REALITY CONSTRAINTS (rank one).  From the two expansions behind (R5):  lam_a <g_a|v2> is real for every a, i.e.
     Im(lam_a <g_a|kappa_X>) = 0;  and <v2|g_x><g_x|v1> is real for every x in X, i.e. Im(<w_X|g_x><g_x|v1>) = 0.
     Proof: s_a(1 - 3f) = conj(lam_a) T_a with T_a = sum_{N_X(a)} s_x phi_x, and lam_a<g_a|v2> = 3 s_a conj(conj(lam_a)T_a)
     + |lam_a|^2 sum|phi|^2 = 3c_a(1-3f) + real.  Column: same with l and psi expanded in A.
(R7) nu_Y + nu_Z <= 1, equality iff E l = l/2 (h = l/2).  Proof: by (R2) yhat = Pi_Y l/sqrt(nu_Y), zhat = Pi_Z l/sqrt(nu_Z)
     are orthonormal and <yhat|l> = sqrt(nu_Y), <zhat|l> = sqrt(nu_Z): Bessel.  <l|h> = nu_Y + nu_Z - 1/2.
     (Point blow-ups: nu = 0 and 1, h = l/2.)

## entry 2 (11:24 UTC) NUMERICAL CHECKS of (R1)-(R5) and the general-rank triple identity: check_rank1.py
All 10-event contexts of the 7 base + 11 extra + 4 split realizations of round3/verify-d20/rlz.py (incl. complex
point-C blow-up, degenerate and split ones).  General-rank identity tr(P_L Pi_Y Pi_Z) = (1-r)/8: error <= 4.4e-16
(r = 9 on (10,11,29) and its blow-up; r = 1 elsewhere).  Rank-one contexts (point-C, point-B, complex point-C, the two
degenerate (10,12,13)/(10,13,12), point split (10,12,12), point-C+B-line split (10,13,13)): dim U = dim U0 = 8 (eight
common trine planes), T1, |h|^2 = 1/4, |lam|^2 = u, (R1), (R2), (R3) (kappa, Gram matrix, P_U v2, <l|v2>), w perp v1,
edge, row, column formulas: all errors <= 1e-14.  LIMITATION: in every test realization kappa_X = 0 and w_X = 0
(nu in {0,1}); the kappa- and w-terms are tested only synthetically (entry 4).

## entry 3 (11:27 UTC) PLANE COUNT AND THE EIGHT-PLANE CASE (PROVED)
Definitions: n_t := dim U0, U0 := {u in U : Pi_A (Pi_Y - Pi_Z) u = 0}.
(P1) [R3-F6 re-derived, r = 1]  n_t in {7, 8}; for every ONB (u_k) of U0 the planes T_k = span(u_k, p_{u_k}) are mutually
     orthogonal common trine planes (reduce Pi_A, Pi_Y, Pi_Z; three lines at 60 degrees); every common trine plane is
     perp psi and meets S_A in a line of U0.  Proof: for u in U, Pi_A p_u lies in A' - U = Cl (p_u perp psi, U), so
     U0 = kernel of the functional u -> <l|p_u> on U (dim 8): n_t >= 7.  For u in U0, span(u, p_u) is Pi_Y/Pi_Z-invariant
     (R1) and Pi_A u = u, Pi_A p_u = 0.  Orthogonality: <u|p_u'> = 0 (different eigenspaces of Pi_Y + Pi_Z),
     <p_u|p_u'> = (3/4)<u|u'>.  Converse: P_T commutes with the Pi_k, so P_T psi in S_A cap S_Y cap T = 0; F = 3/2 on T
     gives E = 0 there; the A-line u of T has p_u in T perp u, so Pi_A p_u = 0.
(P2) CHARACTERIZATION.  n_t = 8  <=>  kappa_Y = 0  <=>  l is an eigenvector of Pi_A Pi_Y Pi_A  <=>  1/2 is a principal
     cosine of (A', Y') of multiplicity 8.  With n_t = 7 exactly seven principal cosines of (A,Y) equal 1/2 and the other
     two have squares = eigenvalues of [[nu_Y, k_Y/2],[conj(k_Y)/2, 1/4]] (basis l, m), k_Y != 0.  Proof: (R3), (R4).
(P3) THEOREM RK1-8.  Let A be a 10-event context with rank-one Omega and eight common trine planes, in a positive
     realization of an open partition.  Let R := (C psi + T_1 + .. + T_8)^perp (it reduces all Pi_k; WLOG C^d is spanned
     by the events, so R = Cl + Y_R + Z_R, Y_R = R cap S_Y of dim |Y| - 9, Z_R likewise).  Then:
     (a) the partition is (10,11,11) and A is its 10-event context (so (10,10,10), (10,10,11), (10,10,12) never have a
         10-context with rank-one Omega and eight planes; with (P1): there rank one => EXACTLY seven planes);
     (b) both Pi_Y Pi_Z l != 0 and Pi_Z Pi_Y l != 0; 0 < nu_Y, nu_Z < 1, nu_Y + nu_Z <= 1;
     (c) Y_R = span(Pi_Y l, Pi_Y Pi_Z l), Z_R = span(Pi_Z l, Pi_Z Pi_Y l), both orthogonal bases; Pi_Y l perp Pi_Z l;
     (d) d = 17 + dim(Cl + Y_R + Z_R) in {20, 21, 22}; with yhat_i, zhat_i the normalized vectors of (c) and phases
         chosen, the tail Gram data are <yhat1|l> = sqrt(nu_Y), <yhat2|l> = 0, <zhat1|l> = sqrt(nu_Z), <zhat2|l> = 0,
         <yhat1|zhat1> = 0, <yhat2|zhat1> = tau_Y > 0, <zhat2|yhat1> = tau_Z > 0, <yhat2|zhat2> = omega;
     (e) (reality, R6) every Y-event has tail component a_y yhat1 + b_y yhat2 with b_y conj(a_y) real, every Z-event
         c_z zhat1 + e_z zhat2 with e_z conj(c_z) real.
     d = 20 is exactly the open sub-case (i-gen) of D20-4 (x1 = <q|l> != 0, q spanning Y_R cap Z_R).
     Proof.  Let X in {Y, Z}, W the other.  By (R3) with kappa = 0, (T1) and (T2) of Lemma T hold for (A, X).  (T3) reads
     Pi_X(2h - l) = v2 - v1 = w_X = 2 Pi_X Pi_W l.  nu_X > 0: otherwise l perp S_X, and S_A - psi = (8 trine lines) + Cl
     has an A-sector, i.e. the pair (A,X) has eight blocks and an A-sector, contradicting Cor 3.62 (exactly nine blocks).
     If |X| = 10 (X_R = Cb one-dimensional): (R2) gives <l|b><b|Pi_W l> = 0 with <l|b> != 0 (nu_X > 0), so
     w_X = 2b<b|Pi_W l> = 0: (T3) holds, Lemma T (|A| = 10, |X| = 10 <= 11; verified D20-3) gives nu_X = 1, l in S_A cap S_X,
     contradicting S_A cap S_X = C psi (Cor 3.56 for (10,10,10), (10,10,11); Cor 3.62 / D20-7 for the pair of 10-contexts
     of (10,10,12)).  This is R3-NT.  In (10,11,11) with A the 10-context: if w_X = 0 for X = Y or X = Z, Lemma T
     (|X| = 11) again gives l in S_A cap S_X, contradicting Cor 3.56(4).  So w_Y, w_Z != 0, which is (b) (nu_X < 1 as
     l is not in S_X; nu_Y + nu_Z <= 1 is (R7)).  (c): Pi_Y l, Pi_Y Pi_Z l are nonzero vectors of the 2-dim Y_R and
     <Pi_Y l|Pi_Y Pi_Z l> = <l|Pi_Y Pi_Z|l> = 0 by (R2).  (d): R = Cl + Y_R + Z_R, dim Y_R = dim Z_R = 2, l not in
     Y_R (else l in S_A cap S_Y); d >= |Z| + 9 = 20 (Cor 3.56(1)); the Gram entries follow from (c) and (R2)
     (<yhat1|zhat1> = 0; P_{Y_R} l = sqrt(nu_Y) yhat1; tau_Y != 0 because Pi_Y Pi_Z l = sqrt(nu_Z) <yhat2|zhat1> yhat2 != 0).
     (e): (R6) with w_Y = 2 sqrt(nu_Z) tau_Y yhat2-direction, v1 = sqrt(nu_Y) yhat1.  QED
     Sanity: point blow-ups (10,12,13) have eight planes with |Y| = 12 (nu = 0, Lemma T inapplicable) and |Z| = 13
     (nu = 1): the proof uses |X| <= 11 (Lemma T's rigid-event counts) and Cor 3.56/3.62, both false there.

## entry 4 (11:29 UTC) THE SEVEN-PLANE (TWO-BLOCK) TAIL: normal form, formulas (PROVED); exclusion OPEN
Setting: rank-one Omega on A (|A| = 10), n_t = 7.  U = U0 (+) Cm (m unit), R := (C psi + T_1 + .. + T_7)^perp reduces
all Pi_k; A_R = span(l, m); dim Y_R = |Y| - 8, dim Z_R = |Z| - 8.
(S1) NEAR-TRINE PLANE.  p := (Pi_Y - Pi_Z) m, phat := (2/sqrt3) p, N := span(m, phat) subset R.  N is Pi_Y- and
     Pi_Z-invariant with Y_N = C y_N, y_N = m/2 + (sqrt3/2) phat, Z_N = C z_N, z_N = m/2 - (sqrt3/2) phat (y_N + z_N = m,
     <y_N|z_N> = -1/2), but N does not reduce Pi_A:  l = alpha phat + l_perp, l_perp perp N, alpha = <phat|l> != 0
     (k_Y = <p|l> = (sqrt3/2) alpha; rephasing m makes alpha > 0).  Y_R = C y_N (+) Y', Z_R = C z_N (+) Z' with
     Y', Z' perp N, dim Y' = |Y| - 9, dim Z' = |Z| - 9.  d = 17 + dim span(l_perp, Y', Z') <= 17 + 1 + (|Y|-9) + (|Z|-9)
     (events spanning C^d; 17 = 1 + 2*7 + dim N).
     Proof: (R1) for u = m: Pi_Y m = m/4 + (sqrt3/4) phat, Pi_Y phat = (sqrt3/4) m + (3/4) phat (rank-one projector onto
     y_N), same for Z with the sign of phat reversed; alpha = 0 would put m in U0 (R4).
(S2) TRIPLE CONSTRAINT.  <l_perp|P_Y' P_Z'|l_perp> = -(3/8) alpha^2 (alpha > 0).  Hence P_Y' l_perp != 0 != P_Z' l_perp.
     Proof: Pi_Y l = (sqrt3/2) alpha y_N + P_Y' l_perp, Pi_Z l = -(sqrt3/2) alpha z_N + P_Z' l_perp; (R2).
(S3) VECTORS.  nu_X = (3/4)alpha^2 + ||P_X' l_perp||^2;  v1^Y = (sqrt3/2) alpha y_N + P_Y' l_perp;
     w_Y = 2 Pi_Y Pi_Z l = (sqrt3/2) alpha y_N + 2 P_Y' P_Z' l_perp  (Pi_Y z_N = -y_N/2); v2^Y = v1^Y + w_Y; likewise for Z
     with y <-> z.  w_X has the component (sqrt3/2) alpha != 0 along X_N: (T3) of Lemma T FAILS for both X = Y and X = Z,
     so the seven-plane case is never covered by Lemma T.
     kappa_Y = (sqrt3/2) alpha m = -kappa_Z;  Pi_A Pi_Y Pi_A on span(l, m) = [[nu_Y, (sqrt3/4) alpha], [(sqrt3/4) alpha, 1/4]].
(S4) BLOCKS OF (A, X).  7 trines + two blocks in R with kappa_8^2 + kappa_9^2 = nu_X + 1/4, kappa_8 kappa_9 =
     ||P_X' l_perp||/2 (> 0, nine blocks as Cor 3.62 demands); sigma_AX = kappa_8 + kappa_9 - nu_X - 1/2, and
     sigma_AX >= 0 (Thm 3.53) <=> ||P_X' l_perp|| >= nu_X^2.
(S5) ROW / COLUMN / GRAM in the two-block tail (from R5, R6): with zeta_a := (lam_a, mu_a) = (<l|g_a>, <m|g_a>):
       row_X:  3c_a(1 - 3 f_X(a)) = |lam_a|^2 (nu_X - sum_{N_X(a)} |phi_x|^2) +- (sqrt3/2) alpha Re(lam_a conj(mu_a))
               (+ for X = Y, - for X = Z), and lam_a conj(mu_a) is REAL for every a (alpha > 0);
       sum:    3c_a(2 - 3(f_Y(a) + f_Z(a))) = |lam_a|^2 (nu_Y + nu_Z - 4||Q_a h||^2),  Q_a = proj. onto span N_Y(a) (+) span N_Z(a);
       col_X:  3c_x(1 - 3f_A(x)) = <v2|g_x><g_x|v1> - |phi_x|^2 sum_{N_A(x)} |lam_a|^2,  Im(<w_X|g_x><g_x|v1>) = 0;
       Gram:   for a != a' with disjoint X-neighbourhoods:  zeta_a^* H_X zeta_a' = -(3/4) s_a s_a',
               H_Y = [[nu_Y - 1/4, (sqrt3/4) alpha], [(sqrt3/4) alpha, 0]],  H_Z = [[nu_Z - 1/4, -(sqrt3/4) alpha], [.., 0]];
       frame:  sum_a zeta_a zeta_a^* = I_2, sum_a s_a zeta_a = 0, |lam_a|^2 = u_a.
     Consequence (Gram phase, generalizing Lemma T's last step): zeta_a = e^{i theta_a} xi_a with xi_a real (reality); on a
     D_X-edge e^{i(theta_a' - theta_a)} = +-1; so if D_X is connected all zeta_a lie in one real plane e^{i theta} R^2, and
     rho_a := xi_a / s_a satisfy rho_a^T H_X rho_a' = -3/4 on D_X-edges, sum c_a rho_a = 0, sum c_a rho_a rho_a^T = I_2.
     In Lemma T (1-dim) these force nu = 1; here H_X is indefinite (det = -3 alpha^2/16) and the 2-dim system has room.
(S6) (10,10,x) SPECIALIZATION (B = the other 10-context, C third).  Y' = C b', beta := <b'|l_perp> > 0 (rephase b'),
     (S2): <b'|P_C' l_perp> = -(3/8) alpha^2 / beta.  For B (b_N := y_N): E b_N = (sqrt3/2) alpha l,
     E b' = beta l + (P_C' - 1/2) b', so Omega_B has RANK TWO and B has exactly the seven common trine planes
     (n_t(B) = 7 = 9 - r_B, the top of F6's range).  The (B,C) pair: blocks = 7 trines + (b_N, -c_N) (kappa = 1/2,
     m_BC = m, p_BC = phat) + (b', P_C' b'); its slack identity gives (3/4) alpha^2 <= kappa_9(1 - kappa_9) <= 1/4, so
     alpha^2 <= 1/3.  So in (10,10,x): a rank-one 10-context forces the other 10-context to have rank exactly two
     with seven planes, i.e. excluding "rank two with seven planes" for 10-contexts would exclude rank one.

## entry 5 (11:31 UTC) checks of entry 4 (synthetic) + structural remark
* synth7.py: synthetic three-subspace configurations (psi + 7 trines + N + 3-dim R', parameters alpha, b', c' solving
  (S2)); NOT GHZ realizations (no events).  Checked to <= 2e-15: tr(Pi_A Pi_B Pi_C) = 0, rank E|S_A = 1, |h|^2 = 1/4,
  (R1), (R2), n_t = 7, kappa = (sqrt3/2) alpha m, P_U Pi_B l = kappa/2, Gram matrix (R3), <l|v2> = nu, P_U v2 = kappa,
  nu formula, w formula (S3), seven principal cosines 1/2, kappa_8 kappa_9 = |P_B' l_perp|/2, sigma >= 0 criterion (S4),
  rank E|S_B = 2, E b_N and E b' formulas, (B,C) slack bound (S6).  6 configurations.  The row/column/Gram formulas
  with kappa != 0 have no event-level test instance (no known realization has seven planes).
* STRUCTURAL REMARK (PROVED).  Splitting an event of Y or Z (twoten SPLIT) or blowing up a Y-Z edge (Prop 1.10) adds a
  direction e perp S_A to S_Y and/or S_Z, so E' = E + ee^* or E + 2ee^* and E'|S_A = E|S_A, U, U0 unchanged.  Hence a
  rank-one 10-context with seven planes in a d = 19 (10,10,10) realization would give rank-one seven-plane 10-contexts
  in (10,10,11), (10,10,12), (10,11,11) (d = 20, 21, 20).  So the seven-plane case cannot be excluded in the larger
  partitions without excluding it in d = 19 (10,10,10); the eight-plane case is not reachable this way (RK1-8(a)).
  In d = 19 (10,10,10) the seven-plane tail is N (+) R' with dim R' = 2 exactly (l_perp, b', c' are pairwise
  non-orthogonal by (S2) and cannot be parallel: then the triple product <l_perp|b'><b'|c'><c'|l_perp> = |l_perp|^2 > 0).

# FINAL REPORT (direction rank1; draft 11:34 UTC, see updates below)
SUMMARY.  Rank-one Omega on a 10-event context A (open partitions, any d) is reduced to two explicit tail problems.
(1) Exact rank-one calculus (entry 1): triple identity Pi_Y l perp Pi_Z l (general rank: tr(P_L Pi_Y Pi_Z) = (1-r)/8),
    nu_Y + nu_Z <= 1, the defect vector kappa_X = P_U(Pi_X - Pi_W) l, the exact Gram matrix
    Pi_A Pi_X Pi_A = P + P_U/4 + nu_X ll^* + (kappa_X l^* + l kappa_X^*)/2, row/column formulas with a kappa-term,
    reality constraints.  (2) Plane count (R3-F6 re-derived): r = 1 gives n_t in {7, 8} common trine planes, and
    n_t = 8 iff kappa = 0 iff l is an eigenvector of Pi_A Pi_Y Pi_A.  (3) THEOREM RK1-8: eight planes are impossible in
    (10,10,10), (10,10,11), (10,10,12) (re-derivation of twoten NT via the verified Lemma T), so there rank one forces
    EXACTLY seven planes; in (10,11,11) eight planes force the generic tail (Pi_Y Pi_Z l != 0 != Pi_Z Pi_Y l,
    Y_R = span(Pi_Y l, Pi_Y Pi_Z l), Z_R = span(Pi_Z l, Pi_Z Pi_Y l), d in {20,21,22}; d = 20 is D20-4's (i-gen)).
    (4) Seven planes: normal form of the two-block tail (near-trine plane N = span(m, phat) not reducing Pi_A,
    l = alpha phat + l_perp, alpha != 0, <l_perp|P_Y'P_Z'|l_perp> = -(3/8) alpha^2), all row/column/Gram formulas;
    (T3) of Lemma T fails for both other contexts, so Lemma T never applies; in (10,10,x) the other 10-context then has
    rank EXACTLY two with seven planes, and alpha^2 <= 1/3.  (5) The seven-plane case is stable under splits and Y-Z
    blow-ups (E|S_A unchanged), so it contains the images of rank-one 10-contexts of d = 19 (10,10,10) (tail dimension
    exactly 4 there); the eight-plane generic (10,11,11) case is not such an image.
OPEN: rank one is NOT excluded: (10,11,11) eight-plane generic tail (all d in {20,21,22}); seven planes in all four
partitions (minimal instance: d = 19 (10,10,10), 4-dim tail).  Rank 2 (part (c)) not attacked beyond (P1) (n_t in {5,6,7})
and the general-rank triple identity.
CLAIMS: R3-F6, R3-TRINE, RK1-TRIPLE, RK1-ID, RK1-CHAR, R3-NT, RK1-8, RK1-7, RK1-SPLIT (PROVED; entries 1, 3, 4, 5);
 RK1-CONJ (CONJECTURE: rank one impossible in the four partitions).
CHECKS: check_rank1.py (all 10-contexts of 22 test realizations incl. complex, split, degenerate; errors <= 1e-14; only
 kappa = 0, w = 0 instances exist), synth7.py (seven-plane linear algebra on synthetic subspace configurations, <= 2e-15).
DEAD ENDS: (a) Lemma T in the seven-plane case ((T3) fails: w_X has X_N-component (sqrt3/2) alpha); (b) the Gram-phase
 step gives only a common real plane for zeta_a = (lam_a, mu_a); the 1-dim trick RS = 1 => nu = 1 does not extend
 (H_X indefinite); (c) summed row formula (kappa cancels), global sums of row/column formulas: consistency identities
 only; (d) per-event Lemma 1.1 / column identities for Y-events in the generic eight-plane tail share the same mixed
 term 2 sigma t_y and give no sign.
NEXT IDEAS: (1) seven planes in d = 19 (10,10,10): 4-dim tail, few parameters, G_AB = (3 s_A s_B^T + conj(lam) phi^T) o N_AB
 (Hadamard product with the biadjacency) with seven singular values exactly 1/2 and the d = 19 basis property;
 (2) (10,10,x): attack 'rank two with n_t = 9 - r = 7' for the other 10-context (it contains rank one);
 (3) generic eight-plane (10,11,11): combine the sector bounds |<yhat2|g_z>|^2 <= 1 - 9c_z, |<zhat2|g_y>|^2 <= 1 - 9c_y
 (twoten S2; yhat2, zhat2 are the sectors), the real tails, and 9c_y = 1 - |a_y|^2 - |b_y|^2 - 8 sqrt(nu_Y nu_Z) tau_Y t_y
 with a degree argument using |Y| = |Z| = 11.

## entry 6 (11:35 UTC) (10,10,x), seven planes: the other 10-context B (PROVED; exact algebra, rank-one input only)
Notation of (S6) (alpha, beta > 0 real, b_N = y_N, b' ; e_C := (P_C' - 1/2) b', ||e_C|| = 1/2).  For b in B write
x_b = <b_N|g_b>, y_b = <b'|g_b>.  Put gamma := nu_B / beta = beta + 3 alpha^2/(4 beta).
(S7) v2^B = sqrt3 alpha b_N + (beta - 3alpha^2/(4beta)) b'; E g_b = rho_b l + y_b e_C with rho_b = <v1|g_b> =
     (sqrt3/2) alpha x_b + beta y_b; <l|e_C> = -(3/8)alpha^2/beta - beta/2 = -gamma/2; phi_b = <v2|g_b> = 2 rho_b - gamma y_b.
(S8) PER-EVENT IDENTITY:  1 - 9 c_b = |phi_b|^2 + (1 - gamma^2) |y_b|^2   for every b in B.
     Proof: Lemma 1.1, 4||E g_b||^2 = 4|rho|^2 + |y|^2 - 4 gamma Re(conj(rho) y) = |2rho - gamma y|^2 + (1 - gamma^2)|y|^2.
(S9) gamma <= 1, i.e. nu_B <= beta = ||P_B' l_perp||  (stronger than sigma_AB >= 0 <=> beta >= nu_B^2).
     Proof: ||v2||^2 = 3alpha^2 + (beta - 3alpha^2/(4beta))^2 = gamma^2 identically, and ||v2|| = 2||Pi_B h|| <= 2||h|| = 1.
     (Summing (S8) over B is then the identity 1 = gamma^2 + 1 - gamma^2.)  Hence 1 - 9c_b >= |phi_b|^2 for all b.
(S10) column for B:  3c_b(1 - 3 f_A(b)) = |phi_b|^2 (1/2 - U_b) + (gamma/2) phi_b conj(y_b),  U_b = sum_{N_A(b)} u_a,
     and phi_b conj(y_b) is real (equivalently x_b conj(y_b) real: the B-tails are real up to phase).
     Proof: col_X of (R5) with <v2|g_b><g_b|v1> = phi_b conj(rho_b), rho = (phi + gamma y)/2; reality from (R6).
     [No sign: Lemma T's step "f_A(x) <= 1/3" would need |phi_b|^2(1/2 - U_b) + (gamma/2) phi_b conj(y_b) >= 0.]

## entry 7 (11:40 UTC) GP8: LEMMA T WITHOUT (T3) -- the Gram-phase step alone (PROVED; check_gp8.py)
GP8.  Let A be a 10-event context with (T1) E g = <l|g> h on S_A and (T2) Pi_A Pi_X Pi_A = P + (Pi_A - P - ll^*)/4 + nu ll^*
for another context X (by (R3) this is exactly kappa_X = 0, i.e. eight common trine planes when Omega has rank one), all
events positive, X of ANY size.  Let D_X be the graph on A with a ~ a' iff N_X(a) cap N_X(a') is empty.  If D_X is
connected then nu = 1 (l in S_A cap S_X).
Proof.  For a != a' the (a,a') entry of (T2) is <g_a|Pi_X|g_a'> = (3/4) s_a s_a' + (nu - 1/4) conj(lam_a) lam_a', and the
left side is a sum over common X-neighbours, so on a D_X-edge conj(r_a) r_a' = -K, r = lam/s, K = 3/(4nu - 1)
(nu = 1/4 would give 0 = (3/4) s_a s_a' on an edge: so D_X has no edge).  On a connected D_X with >= 2 vertices every
r_a != 0.  If nu < 1/4 (K < 0) all r_a are positive multiples of one unit eta, and sum c_a r_a = sum s_a lam_a = <l|psi> = 0
is impossible.  If nu > 1/4, r_a' is a negative multiple of r_a on every edge: D_X is bipartite, |r| = R on one side,
S on the other (R S = K, connectedness), r = R eta resp. -S eta; sum c r = 0 gives R c_1 = S c_2 and
1 = sum c |r|^2 = R(R c_1) + S(S c_2) = RS(c_1 + c_2) = RS, so K = 1, nu = 1.  QED
[This is the last step of Lemma T; (T3) and |X| <= 11 enter Lemma T only through the degree bounds that make D_X connected.]
COROLLARY.  In the eight-plane case (any open partition), D_Y and D_Z are both disconnected (nu_X < 1 by Cor 3.56/3.62).
So the open eight-plane generic (10,11,11) case is: D_Y, D_Z disconnected, i.e. there are proper subsets S_Y, S_Z of A
such that every pair in S_Y x (A - S_Y) has a common Y-neighbour (likewise for Z).
Check (check_gp8.py): in all 14 (context, X) cases with rank-one Omega among the test realizations D_X has NO edge at all
(every pair of A-events has a common X-neighbour, as in AG(2,3)); so GP8's hypothesis never holds there, consistently
(nu = 0 for the 12-contexts, where connectedness would contradict GP8).  The matrix identity (T2) itself: check_rank1.py.

# FINAL REPORT (supersedes the draft above; 11:45 UTC)
SUMMARY.  Target (exclude rank-one Omega on a 10-event context of an open partition) NOT reached; sharpest results:
 * RK1-8 + R3-NT: eight common trine planes are impossible in (10,10,10), (10,10,11), (10,10,12) (any d), so there a
   rank-one 10-context has EXACTLY seven planes; in (10,11,11) eight planes force the generic tail
   (Pi_Y Pi_Z l != 0 != Pi_Z Pi_Y l, Y_R = span(Pi_Y l, Pi_Y Pi_Z l), Z_R = span(Pi_Z l, Pi_Z Pi_Y l), d in {20,21,22},
   real tails), and by GP8 both D_Y and D_Z disconnected.  (Note: eight common trine planes automatically give rank one.)
 * GP8: Lemma T's Gram-phase step needs only (T1), (T2) and connectivity of D_X (no (T3), no size bound).
 * Exact rank-one calculus for every number of planes (RK1-ID): triple identity, kappa-corrected Gram matrix and
   row/column formulas, reality constraints, nu_Y + nu_Z <= 1; plane count n_t in {7,8} with a spectral criterion.
 * Seven planes (RK1-7): explicit normal form of the two-block tail; Lemma T never applies; in (10,10,x) the other
   10-context has rank exactly two with seven planes, alpha^2 <= 1/3, nu_B <= beta, and its events satisfy
   1 - 9c_b = |phi_b|^2 + (1 - gamma^2)|<b'|g_b>|^2.  The seven-plane case is closed under splits / Y-Z blow-ups, so it
   contains the images of rank-one 10-contexts of d = 19 (10,10,10) (4-dim tail there).
 OPEN: (10,11,11) eight-plane generic tail; seven planes in all four partitions; rank 2 (only n_t in {5,6,7} and the
 general triple identity).
CLAIM IDS: R3-F6, R3-TRINE, RK1-TRIPLE, RK1-ID, RK1-CHAR, R3-NT, RK1-8, GP8, RK1-7, RK1-SPLIT (PROVED), RK1-CONJ (CONJECTURE).
FILES: NOTES.md, check_rank1.py, check_gp8.py, synth7.py (this folder).

## entry 8 (11:42 UTC) generic eight-plane (10,11,11): reduced column formula (PROVED, small) and stop
With the phases of RK1-8(d),(e) (g_y tail = e^{i theta_y}(A_y yhat1 + B_y yhat2), A_y, B_y real), Phi_y := e^{-i theta_y} phi_y
= sqrt(nu_Y) A_y + 2 sqrt(nu_Z) tau_Y B_y:
  column:  3 c_y (1 - 3 f_A(y)) = Phi_y (sqrt(nu_Y) A_y - U_y Phi_y),
  Lemma 1.1:  1 - 9c_y = (1 - 4 nu_Y) A_y^2 + B_y^2 + 4 sqrt(nu_Y) A_y Phi_y,
  C^2 positivity (Lambda_N >= 0, Lambda_A - Lambda_N >= 0):  (sqrt(nu_Y) A_y - U_y Phi_y)^2 <= 9 c_y min(f U, (1-f)(1-U)).
Lemma T's case is Phi = sqrt(nu_Y) A (tau_Y = 0), where the column is Phi^2(1 - U) >= 0.  No sign in general: the degree
bound |N_A(y)| <= 3 (which GP8 needs to make D_Y connected) is the missing input.  Deadline approaching: stop here.
