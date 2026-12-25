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
