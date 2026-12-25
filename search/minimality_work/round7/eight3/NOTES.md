# round7 / eight3 : eight planes in (10,11,11)

START: 2026-12-25 06:29:26 UTC
DEADLINE: 2026-12-25 07:39:26 UTC (70 min working time)

## Log
- 06:29 start; read CONTEXT2-7, exclusions/13 (3.52-3.56, 3.59-3.62, 3.68-3.71, 3.73-3.76, 3.86), round6 connect8 NOTES and
  verify-connect8 VERDICTS.
- ~06:50 Setup. Pair (A,X) of H8 (X in {Y,Z}, nu = nu_X, chi = chi_X = 2 sqrt(nu_X') tau_X, omega = nu + chi^2 <= 1).
  Bases: S_A = (psi, u_1..u_8, l), S_X = (psi, w_1..w_8, xh1, xh2). U_A (10x10) columns (s_a, alpha_a, lam_a), U_X (11x11)
  columns (s_x, gamma_x, a_x, b_x). Then G = <g_a|g_x> = U_A^* D U_X, 2K = 2<g_a|Pi_X'|g_x> = U_A^* D' U_X with
  D = diag(1, -I_8/2, [sqrt(nu), 0]), D' = diag(2, I_8/2, [0, chi]) (10x11, last block 1x2), G o K = 0,
  G + 2K = M = 3 s s^T + conj(lam) phi^T (phi = sqrt(nu) a + chi b).
  (The setup entry above was written at 06:35 UTC, not 06:50.)
- 06:38 GUIDANCE (nearmiss.py, real pair probe of round 6 rerun 50 s): the recurring pair-level near-miss (residual 1.289e-4)
  sits at the BOUNDARY nu = 1, chi = 0 (l in S_X). In H8, nu_X -> 1 forces omega_X' <= 4(1-nu_X)nu_X -> 0 (C8-KAPPA), so
  C8-FIFTY for X' gives nu_X < 0.99497: the pair problem is hardest exactly where the OTHER context is cheap.
- 06:50 entry 1 (PROVED; checks below). E8-SIGN: the signed overlap matrix is a near partial isometry.
  Notation: y_a = (3 s_a, lam_a) in C^2 (unit vectors, sum_A y_a y_a^* = diag(9,1)); xt_x = (s_x, phi_x) (sum_X xt xt^* =
  diag(1, omega)); M_ax = y_a^* xt_x = 3 s_a s_x + conj(lam_a) phi_x; eps^x_a = +1 if a ~ x, -1 otherwise; N = eps o M = G - 2K.
  (a) N N^* = I_10 - (1 - omega) conj(lam) lam^T; N^*N = I_X - P_{X_R} + conj(phi') phi'^T, phi'_x = 2<l|g_x> - phi_x
      (= sqrt(nu) a_x - chi b_x); spectra (1^9, omega) and (1^9, omega, 0^{|X|-10}).
  (b) (3P) for a != a': sum_{x in N(a)\N(a')} M_ax conj(M_a'x) = (9 s_a s_a' + conj(lam_a) lam_a')/4 = y_a^* y_a'/4;
      (SA) sum over the symmetric difference = y_a^* y_a'/2; common neighbours: y_a^* diag(1/12, nu - 1/4) y_a' (T2);
      common non-neighbours: y_a^* diag(5/12, chi^2 - 1/4) y_a'.
  (c) (R) Xi_{N(a)} y_a = diag(1/3, nu) y_a  (Xi_N = sum_{x in N} xt_x xt_x^*);  (C) Lam_{N(x)} xt_x = (3 s_x, <l|g_x>).
  Proof: G = U_A^* D U_X, 2K = U_A^* D' U_X (setup entry). (D - D')(D - D')^* = diag(1, I_8, nu + chi^2) gives (a) for N N^*,
  (D-D')^*(D-D') gives N^*N. G(2K)^* = U_A^* D D'^* U_A, D D'^* = diag(2, -I_8/4, 0), and <g_a|P_U|g_a'> = -s_a s_a' -
  conj(lam_a) lam_a' (a != a') give (3P), because G_ax = M_ax [a~x], 2K_a'x = M_a'x [a' !~ x]; (SA) = (3P) + its adjoint
  (G(2K)^* is Hermitian). (R): sum_x xt_x conj(G_ax) = (<psi|g_a>, <2 Pi_X h|g_a>) = (s_a, nu lam_a) as Pi_A 2Pi_X h = nu l
  (Prop 3.75(a), kappa = 0). (C): sum_a y_a G_ax = (3<psi|g_x>, <l|g_x>). [Also: (3P) is Prop 3.72 (P1) plus Hermiticity of
  Pi_A Pi_X Pi_X' Pi_A = P - P_U/8 in H8.]
  CHECKS (check_sign.py, seed 3: 39 genuine twisted-split realizations of H33, 78 rank-one eight-plane (A,X) pairs, |X| =
  12..18, nu in [0,1], chi^2 up to 0.98, complex): (a) 8.7e-15, spectra 9.4e-15, (R) 4.6e-15 (780), (3P) and (SA) 1.1e-15
  (7020 ordered pairs each), (C) 3.7e-15 (1192); 132 nested pairs, all with u_a + u_a' = 1 (twins u', u''), see entry 2.
- 06:53 entry 2 (PROVED). E8-SPERNER. In H8, for X in {Y,Z}:
  (a) N_X(a) \ N_X(a') != {} for all a != a' in A: the ten X-neighbourhoods of A form an antichain (no nesting, all distinct);
  (b) |N_X(a)| >= 2 for every a in A.
  Also (general, any realization) E8-ISO: if N_X(a) = {x} and N_A(x) = {a} then g_x = e^{it} g_a, so dim(S_A cap S_X) >= 2.
  Proof. (a) If N_X(a) is contained in N_X(a'), the left side of (3P) is an empty sum, so 9 s_a s_a' + conj(lam_a) lam_a' = 0.
  Taking moduli, u_a u_a' = 81 c_a c_a' = (1 - u_a)(1 - u_a') (|lam_a|^2 = u_a, Prop 3.75), i.e. u_a + u_a' = 1. As sum_A u = 1,
  the other eight events of A are rigid; but A has at most two rigid events (Theorem 3.1 / Cor 3.2 as used in Cor 3.62:
  three would force 12 events in the 11-event contexts). E8-ISO: Pi_X g_a = <g_x|g_a> g_x and Pi_A g_x = <g_a|g_x> g_a, so
  s_a = <psi|Pi_X g_a> = <g_x|g_a> s_x and s_x = <g_a|g_x> s_a; s_a s_x > 0 gives |<g_a|g_x>| = 1. (b) N_X(a) = {} gives
  s_a = sum_x <g_a|g_x> s_x = 0. If N_X(a) = {x}, then by (a) no a' != a is adjacent to x (else N_X(a) in N_X(a')), so
  N_A(x) = {a}, and E8-ISO gives dim(S_A cap S_X) >= 2 (g_a is not a multiple of psi since c_a < 1), against Cor 3.56(4).
  CHECK: check_sign.py records every nested pair of the 78 genuine pairs: all 132 have |9ss'+conj(lam)lam'| <= 1.4e-15 and
  u_a + u_a' = 1 to 2e-15 (there A has 8 rigid events, so (a) is not contradicted, as it must be).
- 06:53 GUIDANCE (nm_inspect.py): the nu = 1 near-miss has an antichain of A-neighbourhoods (consistent with E8-SPERNER), but
  its A-X support graph has TWO components (a hexagon a3-x6-a4-x0-a8-x7 and a (7,8) part). Prop 3.82(a): at most
  dim(S_A cap S_X) components, i.e. 2 at nu = 1 and 1 for nu < 1. So the near-miss lives only at nu = 1 (excluded in H8).
- (clock check 06:57 UTC; the two entries above labelled 06:50/06:53 were written at 06:43/06:45)
- 06:57 entry 3 (PROVED). Small structural facts in H8 (X in {Y,Z}).
  E8-TWO-A (A-side analogue of C8-TWO). |N_X(a)| = 2 implies c_a <= 1/12 (u_a >= 1/4). Hence at most three events a of A
  have |N_Y(a)| = 2 or |N_Z(a)| = 2. Proof: first component of (R): sum_{x in N(a)} c_x (3 + r_a conj(f_x)) = 1
  (r = lam/s, f = phi/s). By C8-F |phi_x|^2 <= u_x, so each term is <= 3c_x + |r_a| sqrt(c_x(1-9c_x)) <= (1 + sqrt(1+|r_a|^2))/6
  (put 9c_x = (1 - cos t)/2). With two terms, sqrt(1+|r_a|^2) >= 2, |r_a|^2 = u_a/c_a >= 3, i.e. 9c_a <= 3/4. Four such
  events would carry all of sum_A u = 1 and leave six rigid events (Theorem 3.1). [n_a = 1 is excluded by E8-SPERNER(b).]
  E8-FK (Frobenius-Koenig). (a) The 11 x 11 overlap matrix G_YZ = (<g_y|g_z>) is invertible; hence for every T in A,
  |cap_{a in T} N_Y(a)| + |cup_{a in T} N_Z(a)| <= 11 (and Y <-> Z); in particular |N_Y(a)| + |N_Z(a)| <= 11.
  (b) G_AX (10 x 11) has rank 10 with kernel C conj(b) (Prop 3.86(c)); hence |N_A(x)| + |N_X'(x)| <= 11 for x in X (X' the
  other 11-context), and |N_X(T)| >= |T| + 1 for every non-empty T in A unless b_x = 0 for all x in N_X(T).
  Proof. (a) S_Z = C psi (+) (Z-lines of the trine planes) (+) Z_R and Pi_Y maps psi -> psi, w_j -> -v_j/2, and on R the
  plane Z_R onto Y_R with matrix [[<yh1|zh1>, <yh1|zh2>],[<yh2|zh1>, <yh2|zh2>]] = [[0, tau_Z],[tau_Y, *]] of determinant
  -tau_Y tau_Z != 0 (Theorem 3.76(b)(3)); these pieces lie in mutually orthogonal reducing subspaces, so Pi_Y: S_Z -> S_Y
  is injective, both have dimension 11, and G_YZ is invertible. For T in A the rows cap_T N_Y(a) of G_YZ vanish on the
  columns cup_T N_Z(a) (a common A-neighbour of y and z makes y, z non-adjacent: triangle-freeness), and an invertible
  n x n matrix has no zero p x q submatrix with p + q > n. (b) Rows N_A(x) of G_AX' (rank 10, so all rows independent) vanish
  on the columns N_X'(x): p independent rows supported on 11 - q columns force p + q <= 11. For T in A, the columns of G_AX
  outside S = N_X(T) vanish on the rows T, so they lie in C^{A\T}; if 11 - |S| > 10 - |T| they are dependent, and the only
  dependency of the columns of G_AX is conj(b) (kernel), which then vanishes on S.
  CHECKS (check_synth.py, 18 synthetic eight-plane models of round 5, d = 20, 21, 22, 36 (A,X) pairs): the operator forms
  of E8-SIGN: Pi_A(1-2Pi_X')Pi_X(1-2Pi_X')Pi_A = Pi_A - (1-omega) l l^* (2.8e-15), Pi_A Pi_X Pi_X' Pi_A = P - P_U/8
  (6.4e-16), Pi_A Pi_X Pi_A (5.6e-16), Pi_A 2Pi_X h = nu l (1.8e-15), Pi_X(1-2Pi_X')Pi_A(1-2Pi_X')Pi_X = Pi_X - P_{X_R} + pp^*,
  p = Pi_X(2l - 2h), |p|^2 = omega (1.2e-14); G_YZ invertible in all 18 models (smallest singular value 4.1e-3).
- (clock: the entry above labelled 06:57 was written at 06:53 UTC.)
- 07:00 entry 4.
  (i) E8-MIN (PROVED, a remark that prunes future work): (3P), (SA) and E8-SIGN(a) for N N^* follow from (R), the pair
      identity (T2) [y_a^* Xi_{C(a,a')} y_a' = y_a^* diag(1/12, nu-1/4) y_a'] and sum_X xt xt^* = diag(1, omega); likewise the
      X-side forms follow from (C) and the Gram identity of Prop 3.86(b). E.g. (3P) = y_a^* Xi_{N(a)} y_a' - y_a^* Xi_C y_a'
      = (Xi_{N(a)} y_a)^* y_a' - y_a^* M_X y_a' = y_a^* (diag(1/3,nu) - diag(1/12,nu-1/4)) y_a'. So the pair system of H8 is:
      frames + (R) + (C) + the two Gram identities; (SIGN) is a convenient packaging (N = G - 2K is a partial isometry up
      to rank one), not new information. The genuinely new consequences are the zero-sum ones: E8-SPERNER.
  (ii) E8-IRR (PROVED). For x in X with n_x >= 4 and U_x < 1: |phi_x| (1 - U_x) < chi |B_x| and
      4 c_x (1 - U_x)^2 <= 4 c_x (n_x - 3 - U_x)(1 - U_x) <= chi^2 B_x^2. Hence for eta in (0,1], the X-events with n_x >= 4
      and U_x <= 1 - eta ("irregular") have total probability <= chi^2/(4 eta^2) and total sum |phi_x|^2 <= chi^2/eta^2.
      Proof: Prop 3.86(d): c(n-3-U) + (1-U)Phi^2 = chi B Phi with c(n-3-U) > 0 for n >= 4 (U < 1 is automatic for n = 4,
      Theorem 3.1); so (1-U)Phi^2 < chi B Phi <= chi|B||Phi| and c(n-3-U) <= max_Phi [chi B Phi - (1-U)Phi^2] =
      chi^2 B^2/(4(1-U)); n - 3 - U >= 1 - U; sum_x B_x^2 = 1 (b is a unit vector).
      CHECK: the general column identity c(n-3-U) + (1-U)|phi|^2 = conj(phi_x)<w_X|g_x> holds on 1146 events of 76 genuine
      pairs (check_sign.py seed 5, 2.5e-15), |w_X|^2 = omega - nu (7.2e-15); the n >= 4, U < 1 case does not occur there
      (vacuous), the bounds are one-line algebra from the identity.
  (iii) E8-NU (PROVED corollary of C8-FIFTY and C8-KAPPA). In H8, nu_X < (1 + sqrt(0.98))/2 = 0.994975 for X = Y, Z.
      Proof: for nu_X >= 1/2, t -> t + 4 nu_X (1 - nu_X - t)/(1 - t) is decreasing on [0, 1 - nu_X] (derivative
      1 - 4nu_X^2/(1-t)^2 <= 0), so omega_X' <= nu_X' + chi_X'^2 <= 4 nu_X (1 - nu_X) (C8-KAPPA); C8-FIFTY gives
      4 nu_X (1 - nu_X) > 1/50.
  GUIDANCE (resid_map.py, real pair probe at FIXED nu, chi^2 free, 25 s each; resid_map.log): best residuals
      nu = .05: 6.8e-4 (chi^2 = 0), .15: 8.3e-4 (chi^2 = 0), .3: 9.9e-4 (chi^2 = .39), .5: 6.7e-4 (chi^2 = .5 = 1 - nu,
      omega = 1), .7: 5.7e-4 (chi^2 = 0), .85: 2.6e-4 (chi^2 = 0), .95: 1.5e-4 (chi^2 = .044); free nu: 1.29e-4 at nu = 1.
      So the pair problem is closest to feasible on the BOUNDARY chi = 0, where (T3) of Lemma 3.68 holds exactly and the
      exact problem is excluded by Lemma 3.68 for nu < 1; the residual decreases towards the nu = 1 two-component
      near-miss. A pair-level proof of C8-PAIR therefore needs a ROBUST Lemma 3.68 (small chi); E8-IRR is its first step
      (irregular events are light and have small phi when chi is small).
