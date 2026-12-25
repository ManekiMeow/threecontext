# round7 / rank56 -- running log

START: 2026-12-25 06:29:25 UTC
DEADLINE (70 min working time): 2026-12-25 07:39 UTC

Direction: r = 2 with n_t in {5,6} (RK2-56DEG), then r = 3.

## Log

### entry 1 (06:39 UTC) reading done; setting and plan
Read CONTEXT2-7, exclusions/13 (3.52-3.88), round6/rank2/NOTES.md, verify-rank2/VERDICTS.md, bb_tail.py, ref_bb_iv.cpp, opt_nt.py,
check_56.py. Setting (as in opt_nt.py / check_56.py): r = rank E|S_A = 2, n_t = 7 - m common trine planes, m in {1,2};
U = ker E cap A' (dim 7) = U_0 (+) U_1, dim U_1 = m; for u in U_1 the plane N_u = span(u, phat_u) reduces Pi_B, Pi_C (RK2-HALF).
R = (C psi + T_1..T_{n_t})^perp = N (+) R1, N = sum_{u in ONB U_1} N_u. On R: A_R = U_1 (+) L, B_R = span(b_u) (+) B_1,
C_R = span(c_u) (+) C_1 (b_u = u/2 + (sqrt3/2)phat_u, c_u = u/2 - (sqrt3/2)phat_u), B_1, C_1 subset R1, L subset span(phat_u) + R1.
Plan: (A) observe that the verified interval certificate of RK2-TAIL3 proves it for Re tr(P_A P_B Q) <= -1/8 and any 0 <= Q <= 1
("TAIL3<=");  (B) exact structure lemma for n_t in {5,6}: the triple (L, B_1, Pi_C|R) satisfies the hypotheses of TAIL3<= with
constraint value -1/8 - (3/8) eps, eps = sum_u ||Pi_A phat_u||^2;  (C) loss bounds D_AX <= D*_AX + O(sqrt eps) -> small-tilt
theorem;  (D) numerics for m = 1, 2 and for r = 3;  (E) rank bookkeeping (which (r_A, r_B, r_C, n_t) remain).
