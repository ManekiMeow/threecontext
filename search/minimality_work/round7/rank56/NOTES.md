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

### entry 2 (06:48 UTC) TAIL3<= : the verified certificate covers an inequality constraint and contractions (COMPUTER-ASSISTED)
STATEMENT (R56-TAIL3LE). Let A*, B* be 2-dimensional subspaces of a Hilbert space and Q an operator with 0 <= Q <= 1 such that
Re tr(P_A* P_B* Q) <= -1/8. Put D_AB = tr|P_A* P_B* P_A* - P_A*/4| (on A*), D_AC = tr|P_A* Q P_A* - P_A*/4|, D_BC = tr|P_B* Q P_B* - P_B*/4|.
Then D_AB, D_AC, D_BC are not all >= tau, for tau in {7/12, 0.55, 0.54}; more precisely D_AB >= tau implies D_AC + D_BC < 2 tau.
PROOF. This is exactly what the interval-arithmetic certificate round6/verify-rank2/ref_bb_iv.cpp (mode 3) proves, re-read today:
(i) the bound used is D_AC + D_BC = tr((W_A + W_B)Q) - (tr W_A + tr W_B)/4 <= tr(W_A + W_B - mu Lam)_+ + mu tr(Lam Q) - (...)/4 with
Lam = P_A*P_B* + P_B*P_A*, valid for every 0 <= Q <= 1 (W_A, W_B the sign operators of the two compressions, which exist for any
Hermitian Q); (ii) every multiplier used is mu >= 1e-3 > 0 (search starts at mu = 1, moves by factors 1.6^(+-1) and their roots,
fallback 1e-3; lines 89-93), so tr(Lam Q) <= -1/4 gives mu tr(Lam Q) <= -mu/4, which is the term '-mu/4' of the certified quantity
tr Z - mu/4 - offset + errors (line 74); (iii) boxes are dropped only if D_AB < tau, k8 > k9, or k8(1-k8) + k9(1-k9) < 1/4, and the last
condition follows from tr(Lam Q) <= -1/4 and 0 <= Q <= 1 because the negative eigenvalues of Lam are -k_j(1-k_j); (iv) the type
W = -1 gives D <= 1/2 for any Q >= 0; (v) the symmetry reductions (common phase of (u8, v8), complex conjugation) hold for
contractions as for projectors. Nothing else about Q is used. So the referee's verified runs (tau = 7/12 target 1.1656, tau = 0.55
target 1.0999, tau = 0.54 target 1.0799; VERDICTS.md 04:47-04:57) prove R56-TAIL3LE. (Status COMPUTER-ASSISTED, by the verified code.)
REMARK. RK2-TAIL3 as stated in round 6 (equality -1/8, Q a projector) is the special case.

### entry 3 (06:49 UTC) R56-STR: structure of the tail for r = 2, n_t = 7 - m, m in {1, 2} (PROVED; check_str.py)
Setting: realization (positivity not needed here), A a 10-event context with r = 2 and n_t = 7 - m, m in {1,2}; B, C the other
contexts. U = ker E cap A' (dim 7, Lemma 3.74(b)), U_0 its trine part (dim n_t), U_1 = U - U_0 (dim m). ONB u_1..u_7 of U with
u_k in U_0 for k <= n_t and u_k in U_1 for k > n_t; p_k = (Pi_B - Pi_C)u_k, phat_k = (2/sqrt3)p_k; N_k = span(u_k, phat_k);
b_k = u_k/2 + (sqrt3/2)phat_k, c_k = u_k/2 - (sqrt3/2)phat_k; T_k = N_k (k <= n_t) the common trine planes; N = sum_{k > n_t} N_k;
R = (C psi + T_1 + .. + T_{n_t})^perp; R1 = R - N; L = A' - U (dim 2).
(a) R reduces Pi_A, Pi_B, Pi_C; N and R1 reduce Pi_B, Pi_C. S_A cap R = U_1 (+) L =: A_R, L subset span(phat_k : k > n_t) (+) R1,
    Pi_B|R = sum_{k>n_t} b_k b_k^* + P_B1, Pi_C|R = sum_{k>n_t} c_k c_k^* + P_C1, with B1 = S_B cap R1, C1 = S_C cap R1 of dimensions
    |B| - 8, |C| - 8.
(b) Gamma : L -> C^m, (Gamma l)_k = <phat_k|l>, and J = P_R1|L satisfy Gamma^*Gamma + J^*J = 1_L, and
    eps := tr Gamma^*Gamma = sum_{k > n_t} ||Pi_A phat_k||^2 = sum_{u in any ONB of U} ||Pi_A phat_u||^2 = (16/3)||kappa||_HS^2 (RK2-56).
(c) (Constraint.) tr(P_L P_B1 P_C1) is real and equals -1/8 - (3/8) eps. Also P_B1 Pi_C = P_B1 P_C1.
(d) (Blocks.) With X := (sqrt3/4) Gamma (m x 2), in the decomposition A_R = U_1 (+) L the operators Y_X^A = Pi_A Pi_X Pi_A - Pi_A/4
    - (3/4)P (X = B, C) vanish off A_R and are
       Y_B^A = [[0, X], [X^*, 4X^*X + H*_B]],   Y_C^A = [[0, -X], [-X^*, H_C]],
    H*_B := P_L P_B1 P_L - 1/4, H_C := P_L Pi_C P_L - 1/4 = 4X^*X + P_L P_C1 P_L - 1/4. So D_AB := tr|Y_B^A| and D_AC := tr|Y_C^A| are
    the trace norms of these (2+m) x (2+m) matrices.
(e) Y_C^B = Pi_B Pi_C Pi_B - Pi_B/4 - (3/4)P vanishes off B1 and D_BC := tr|Y_C^B| = tr|P_B1 P_C1 P_B1 - P_B1/4|.
PROOF. (a) psi and the T_k reduce all three projectors (Pi_X psi = psi; T_k common trine planes), hence so does R. By RK2-HALF
 (Lemma 3.74(b) for u in U) N_k reduces Pi_B, Pi_C, which act on N_k as b_k b_k^*, c_k c_k^*, and N_j perp N_k for j != k. u_k perp psi
 and p_k perp psi (3.74(b)), and N_k perp T_j for j <= n_t (orthogonal planes), so N subset R; then R1 = R - N reduces Pi_B, Pi_C.
 S_X = C psi (+) (X-lines of the T_k) (+) (S_X cap R) for X = B, C, and S_X cap R = (S_X cap N) (+) (S_X cap R1) with S_X cap N =
 span(b_k) resp. span(c_k): dimensions |X| - 1 - n_t - m = |X| - 8. For A: S_A = C psi (+) U_0 (+) U_1 (+) L; U_0 subset sum T_k, U_1
 subset N subset R; L perp psi, L perp U, and L perp phat_k for k <= n_t (Pi_A phat_k = 0), so L perp T_k and L subset R. As l in L is
 perp to every u_k, its N-component is sum_{k>n_t} <phat_k|l> phat_k.
 (b) For l in L: ||l||^2 = ||P_N l||^2 + ||P_R1 l||^2 = ||Gamma l||^2 + ||J l||^2. Pi_A phat_k is in L (3.74(c)), so ||Pi_A phat_k|| =
 ||P_L phat_k|| and sum_k ||P_L phat_k||^2 = tr(P_L P_span(phat)) = tr Gamma^*Gamma; for k <= n_t, Pi_A phat_k = 0. The last equality
 is RK2-56(b) (||Pi_A phat_u||^2 = (16/3)||kappa^* u||^2).
 (c) For l in L: <b_k|l> = (sqrt3/2)<phat_k|l>, <c_k|l> = -(sqrt3/2)<phat_k|l> (l perp u_k); <b_j|c_k> = -delta_jk/2; b_j perp C1,
 c_k perp B1. So <Pi_B l|Pi_C l> = sum_k (sqrt3/2)(-sqrt3/2)(-1/2)|<phat_k|l>|^2 + <l|P_B1 P_C1|l> = (3/8)||Gamma l||^2 + <l|P_B1 P_C1|l>.
 Sum over an ONB of L: tr(P_L Pi_B Pi_C) = (3/8) eps + tr(P_L P_B1 P_C1), and tr(P_L Pi_B Pi_C) = (1 - r)/8 = -1/8 (Lemma 3.74(d)).
 P_B1 Pi_C = P_B1 (sum c_k c_k^* + P_C1) = P_B1 P_C1 (B1 subset R, R reduces Pi_C, B1 perp c_k).
 (d) On C psi Y_X^A = 0; on U_0 (inside the trine planes, decoupled) <u|Pi_X|u'> = <u|u'>/4, so Y_X^A = 0 there; R reduces everything,
 so Y_X^A lives on A_R. Entries: Pi_B u_j = u_j/4 + (sqrt3/4) phat_j, so <u_j|Pi_B|u_k> = delta_jk/4, <u_j|Pi_B|l> = (sqrt3/4)<phat_j|l>
 = (X l)_j, <l|Pi_B|l'> = (3/4)<Gamma l|Gamma l'> + <l|P_B1|l'>; for C, Pi_C u_j = u_j/4 - (sqrt3/4)phat_j and the same computation.
 (e) On the B-lines b of all seven planes N_k (trine or not) Pi_B Pi_C b = Pi_B(-c/2) = b/4; on psi Y = 0; on B1, Pi_B Pi_C Pi_B =
 P_B1 P_C1 P_B1 (B1 subset R1, R1 reduces Pi_C). QED
CHECKS (check_str.py): 30 complex synthetic models (m = 1, 2; dim C1 = 2, 3, 4; eps in [0.014, 0.242]); rank E|S_A = 2 and exactly
 7 - m common trine planes in every model; all identities (b)-(e) to <= 1.5e-15 (full 9-dimensional trace norms vs the blocks).
