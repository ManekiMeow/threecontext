# VERDICTS for direction rank56 (round 7)

Start: 2026-12-25 07:23:13 UTC. Deadline (50 min): 08:13:13 UTC.

Files read: CONTEXT2-7.md, exclusions/13 (Lemma 3.74, Prop 3.89, 3.90, 3.95, 3.96, Lemma 3.98, Thm 3.99), rank56/NOTES.md
(entries 1-11 + FINAL REPORT), round6/verify-rank2/ref_bb_iv.cpp (md5 bae9b37b..., identical copy compiled here).
Citation map (round-6 name -> repository number): RK2-HALF = Prop 3.89(a); RK2-DUAL = Prop 3.89(b); RK2-DEG+ = Prop 3.90(a);
RK2-56 = Prop 3.96(d)-(g) (kappa of round 6 = Upsilon of 3.96(e)); RK2-TAIL3 = Lemma 3.98(a); RK2-DEG3 = Thm 3.99(a).

My own checks: ref_str.py (independent builder: C psi + n_t trine planes + m tilted planes + R1, L a random 2-plane of
span(phat_k, k > n_t) + R1, triangle-free trace imposed in half of the models, then a RANDOM UNITARY; every object U, L, U_0,
U_1, R, N, R1, B1, C1, Gamma, J recomputed from (Pi_A, Pi_B, Pi_C, psi) only).  Log ref_str_3.log: 23 models, m = 1, 2,
dim C1 = 2, 3, 4, eps in [1e-5, 0.68]; rank E|S_A = 2 and n_t = 7 - m recovered in all; every identity of R56-STR (a)-(e),
R56-RED to <= 1.0e-14; LOSS/pinching/DUAL inequalities never violated (max of lhs - rhs: -2.6e-3, -9.6e-5, -2.6e-3, -0.278);
BLOCK on 20000 random complex cases: min(rhs - lhs) = 1.6e-7 >= 0.

## R56-STR -- CORRECT (07:29 UTC)
Re-derived (a)-(e) line by line. (a) psi, T_k reduce all three projectors, so R does; N_k reduces Pi_B, Pi_C (Prop 3.89(a));
N_k perp T_j since <p_j|p_k> = (3/4)<u_j|u_k> = 0 and p perp U; S_A = C psi + U_0 + U_1 + L with L perp psi, U and
L perp p_k (k <= n_t) because <l|p_k> = <l|Pi_A p_k> = 0; dimension count |X| - 1 - n_t - m = |X| - 8. (b) l in span(phat_k) + R1
gives Gamma*Gamma + J*J = 1; Pi_A phat_u in L (3.74(c) proof) gives eps = sum ||Pi_A phat_u||^2, basis independent (HS norm of
u -> Pi_A D u), = (16/3)||Upsilon||_HS^2 by Prop 3.96(e). (c) <b_k|l> = (sqrt3/2)<phat_k|l>, <c_k|l> = -(sqrt3/2)<phat_k|l>,
<b_k|c_k> = 1/4 - 3/4 = -1/2, B1 perp c_k, C1 perp b_k: <Pi_B l|Pi_C l> = (3/8)|Gamma l|^2 + <l|P_B1 P_C1|l>; Lemma 3.74(d)
(triangle-freeness) gives -1/8. (d) Pi_B u_j = u_j/4 + (sqrt3/4)phat_j etc.; 4X*X = (3/4)Gamma*Gamma. (e) on b_k (k > n_t)
Pi_B Pi_C b_k = |<b_k|c_k>|^2 b_k = b_k/4; R1 reduces Pi_C. Numerically confirmed on independent rotated models (above).
Notation only: "(16/3)||kappa||_HS^2" = (16/3)||Upsilon||_HS^2 of Prop 3.96(e).

## R56-RED -- CORRECT (07:29 UTC)
dim L = 9 - 7 = 2, dim B1 = |B| - 8 = 2 for |B| = 10; P_B1 Pi_C = P_B1 P_C1 (B1 in R, R reduces Pi_C, B1 perp c_k) gives
Re tr(P_L P_B1 Pi_C) = tr(P_L P_B1 P_C1) = -1/8 - 3eps/8 <= -1/8 and P_B1 Pi_C P_B1 = P_B1 P_C1 P_B1 (D_BC exact);
P_L Pi_C P_L - 1/4 = H_C on L. Checked (RED identity 4.2e-16, D_BC exact 4.7e-15).

## R56-LOSS -- CORRECT (07:29 UTC)
Triangle inequality with [[0,-X],[-X*,0]] (eigenvalues +-sigma_i(X)), pinching for the lower bound, tr 4X*X = (3/4)eps,
||Gamma||_1 <= sqrt(rank)||Gamma||_HS; rank Gamma = dim span{Pi_A phat_k : k > n_t} = 7 - n_t = m (kernel of u -> Pi_A p_u is
U_0). Only rank <= m is needed. Checked on all models.

## R56-BLOCK -- CORRECT (07:29 UTC)
Re-derived: Y = [[0,XP_s],[P_sX*,0]] + Y_b; Y_b = [[0,X_b],[X_b*,H_b]] (+) H_s since X_b P_s = 0; with Z_+ = [[Delta_+,X_+],
[X_+*,H_+]], Z_- = [[Delta_-,-X_-],[-X_-*,H_-]] (PSD, Schur complement 0) one checks entrywise that
(Z_+ + Delta_- (+) 0) - (Z_- + Delta_+ (+) 0) = [[0,X_b],[X_b*,H_b]]; trace norm <= sum of traces = tr H_+ + tr H_- +
2tr(Delta_+ + Delta_-), and tr(Delta_+ + Delta_-) = tr(X P_b |H|^{-1} P_b X*). The "(3/8)eps/eta" remark: 2||X||_HS^2/eta =
(3/8)eps/eta. Random test min slack 1.6e-7 >= 0.

## R56-DUAL -- CORRECT (07:29 UTC)
D_AC = tr(W Y_C^A) = tr(W_LL H_C) - 2Re tr(W_ML X*); column of a contraction: W_ML*W_ML <= 1 - W_LL^2, Douglas factorisation
W_ML = K(1-W_LL^2)^{1/2}, ||K|| <= 1, so |tr(W_ML X*)| <= ||X(1-W_LL^2)^{1/2}||_1; P_L P_C1 P_L = J*P_C1 J (C1 in R1);
tr(Lam_1 P_C1) = tr(JJ*P_B1P_C1) + conj(same) = 2tr(P_L P_B1 P_C1) = -1/4 - 3eps/4; tr(MQ) <= tr M_+ for 0 <= Q <= 1, mu >= 0.
Checked with true sign operators and mu in {0,0.3,1,3,10}: max(D_AC + D_BC - bound) = -0.278.

## R56-NT -- CORRECT (07:29 UTC)
"Common trine plane" is symmetric in the three contexts; Lemma 3.74(c) (applied to any 10-event context, it is stated for an
arbitrary 10-event context with Y, Z the other two) identifies n_t(X) with the largest number of pairwise orthogonal common trine
planes (maximality: orthogonal planes have orthogonal A-lines inside U_0). So n_t(A) = n_t(B) and 9 - 2r_X <= n_t <= 9 - r_X for
both; the rank ranges listed (n_t = 6: r in {2,3}; 5: {2,3,4}; <= 4: r >= 3; 7: {1,2}) follow by arithmetic.
