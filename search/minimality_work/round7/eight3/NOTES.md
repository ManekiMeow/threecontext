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
