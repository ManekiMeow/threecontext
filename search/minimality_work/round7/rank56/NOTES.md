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
Then D_AB, D_AC, D_BC are not all >= tau, for tau in {7/12, 0.55, 0.54}. [Sum form, only for the sign types +1 and reflection:
if D_AB >= tau and neither compression P_A* Q P_A* - 1/4, P_B* Q P_B* - 1/4 is negative definite, then D_AC + D_BC <= 2 tau - 1e-4;
a negative definite compression has trace norm <= 1/2, which is how the 'not all three' form follows.]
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

### entry 4 (06:53 UTC) R56-RED, R56-LOSS, R56-BLOCK, R56-SMALL (proved / computer-assisted via R56-TAIL3LE)
R56-RED (PROVED, from R56-STR). In the setting of entry 3 with |B| = 10, the triple (A*, B*, Q) = (L, B1, Pi_C) satisfies the
 hypotheses of R56-TAIL3LE: dim L = dim B1 = 2, 0 <= Pi_C <= 1, Re tr(P_L P_B1 Pi_C) = tr(P_L P_B1 P_C1) = -1/8 - (3/8) eps <= -1/8.
 Its three numbers are D*_AB = tr|H*_B|, D*_AC = tr|H_C| (the LL-blocks of entry 3(d), H*_B without the 4X^*X term) and
 D*_BC = tr|P_B1 Pi_C P_B1 - 1/4| = D_BC (exact). Hence D*_AB, D*_AC, D_BC are not all >= 0.54.
 Proof: entry 3(a), (c), (e) and P_B1 Pi_C P_B1 = P_B1 P_C1 P_B1.
R56-LOSS (PROVED). D*_AC <= D_AC <= D*_AC + 2||X||_1 and D_AB <= D*_AB + 2||X||_1 + (3/4) eps, where ||X||_1 = (sqrt3/4)||Gamma||_1
 <= (sqrt3/4) sqrt(m eps); rank Gamma = m exactly.
 Proof: Y_C^A = (0 (+) H_C) + [[0,-X],[-X^*,0]], and the second matrix has eigenvalues +-sigma_i(X), so trace norm 2||X||_1
 (triangle inequality); the lower bound is pinching. Y_B^A = (0 (+) H*_B) + (0 (+) 4X^*X) + [[0,X],[X^*,0]], tr(4X^*X) = (3/4)tr Gamma^*Gamma.
 Cauchy-Schwarz on singular values: ||Gamma||_1 <= sqrt(rank) ||Gamma||_HS. rank Gamma = dim span{Pi_A phat_k : k > n_t} = m, because
 u -> Pi_A phat_u is linear on U with kernel U_0 (Lemma 3.74(c)).
R56-BLOCK (PROVED; the loss is second order away from half-cosines). For Hermitian H and any split 1 = P_s + P_b into spectral
 projections of H with H invertible on ran P_b:  tr|[[0,X],[X^*,H]]| <= tr|H| + 2||X P_s||_1 + 2 tr(X P_b |H|^{-1} P_b X^*).
 Proof: Y = [[0,XP_s],[P_sX^*,0]] + Y_b; the first has trace norm 2||XP_s||_1. Y_b = [[0,X_b],[X_b^*,H_b]] (+) H_s (X_b = XP_b). With
 H_b = H_+ - H_-, X_+- = X P_+-, Delta_+- = X_+- H_+-^{-1} X_+-^* >= 0, the matrices Z_+ = [[Delta_+, X_+],[X_+^*, H_+]] and
 Z_- = [[Delta_-, -X_-],[-X_-^*, H_-]] are PSD (Gram form) and [[0,X_b],[X_b^*,H_b]] = (Z_+ + Delta_- (+) 0) - (Z_- + Delta_+ (+) 0) is a
 difference of PSD matrices, so its trace norm is at most tr H_+ + tr H_- + 2 tr(Delta_+ + Delta_-). Check: check_str.py, 20000 random
 complex cases, min(rhs - lhs) = 0 (no violation). Meaning: the first-order (sqrt eps) loss of R56-LOSS only occurs along eigenvectors
 of H*_B, H_C with eigenvalue near 0, i.e. along near-half cosines; elsewhere the loss is <= (3/8) eps / eta.
R56-SMALL (COMPUTER-ASSISTED: R56-TAIL3LE at 0.54 + proved steps). Positive realization of (10,10,x), x in {10,11,12}, A a 10-event
 context with r = 2 and n_t = 7 - m in {5, 6}, eps = sum_{u in ONB of U} ||Pi_A phat_u||^2 (= (16/3)||kappa||_HS^2). If
   (sqrt3/2) sqrt(m eps) + (3/4) eps <= 13/300 = 7/12 - 0.54,
 i.e. eps <= 0.002307 for n_t = 6 and eps <= 0.001200 for n_t = 5 (in particular eps <= 1/450, resp. 1/850), then some event has at
 least four neighbours in another context.
 Proof: if all cross-degrees are <= 3, RK2-DEG+ (verified, general) for (A,B), (A,C) with base A and for (B,C) with base B (|B| = 10)
 gives tr|Y_B^A|, tr|Y_C^A|, tr|Y_C^B| > 7/12, i.e. D_AB, D_AC, D_BC > 7/12 (entry 3(d), (e)). By R56-LOSS, D*_AC > 7/12 - (sqrt3/2)
 sqrt(m eps) >= 0.54 and D*_AB > 7/12 - 13/300 = 0.54, and D_BC > 0.54: against R56-RED. QED
 (The thresholds: s = sqrt eps solves (3/4)s^2 + (sqrt3/2)sqrt(m) s = 13/300: s = 0.048039 (m = 1), 0.034646 (m = 2).)
 Together with RK2-56(d) (all B-C degrees <= 3 => eps < 0.18484) the open window for n_t = 6 is 0.0023 < eps < 0.185 (n_t = 5:
 0.0012 < eps < 0.185).
CHECKS. check_str.py: the loss bounds and the pinching bound hold on all 30 models (min slack 0.023 >= 0); D_BC exact.

### entry 5 (06:53 UTC) numerics: tilt scan (r = 2) and rank three (NUMERICAL, guidance only)
* opt_nt_r6copy.py (round-6 opt_nt.py, real models, local SLSQP), seeds 11-13, 25 starts each: n_t = 6 and 5 (k = dim C1 = 2):
  max-min of (D_AB, D_AC, D_BC) = 0.5236, attained at eps = 0 (opt_nt_more.log). Confirms round 6.
* opt_eps.py (same, with eps = sum ||P_L phat_k||^2 fixed), n_t = 6, k = 2, 20 starts: eps = 0.002: 0.5231; 0.01: 0.5209; 0.03: 0.5158;
  0.08: 0.5039; 0.15: 0.4946 (opt_eps_m1.log). The max-min DECREASES with the tilt, at first order in eps (slope about -0.25 near 0),
  although R56-LOSS allows a sqrt(eps) increase: the sqrt(eps) mechanism (near-half cosines along Gamma) is not active near the
  optimum. Conjecture R56-MONO: for r = 2, n_t in {5,6}, max-min(eps) <= max-min(0) - c eps with c > 0 (numerically c ~ 0.2).
* opt_r3.py: rank r = 3 with n_t = 6 (all of U trine; A_R = L of dim 3, B_R of dim 3, C_R of dim 3 or 4, constraint
  tr(P_L P_B P_C) = (1 - r)/8 = -1/4): max-min of the three tail numbers = 0.6607 (dim C_R = 3 and 4; 30 starts each), control r = 2:
  0.5236. So for r = 3 the three tail numbers CAN all exceed 7/12 (numerically): the method "RK2-DEG+ (tr|Y| > 7/12 under degrees <= 3)
  + tail lemma" cannot exclude r = 3; it would need a lower bound tr|Y_X| > 0.661 from the degree hypothesis. (The DUAL bound
  (3/4)(1 - def) cannot give this: def can approach 2/9 also outside the (4,6) structures when the deficits are concentrated.)

### entry 6 (06:55 UTC) rank bookkeeping in (10,10,x), x <= 12 (PROVED facts + status table)
R56-NT (PROVED). n_t, the largest number of pairwise orthogonal common trine planes, is a property of the triple (Pi_A, Pi_B, Pi_C);
 so the two 10-event contexts A, B of (10,10,x) have the same n_t, and both satisfy 9 - 2 r_X <= n_t <= 9 - r_X (Lemma 3.74(c)).
 Proof: Lemma 3.74(c) identifies n_t(X) = dim U_0(X) with that largest number, for X = A and X = B; the definition of a common trine
 plane is symmetric in the three contexts.
Consequences / status (A, B the 10-event contexts; "deg4" = some event has >= 4 neighbours in another context):
 n_t = 8: excluded (Theorem 3.76(a)).
 n_t = 7: r_A, r_B in {1,2}; deg4 by Cor 3.85 (r_A = 1) and RK2-DEG3 (r_A = 2).
 n_t = 6: r_A, r_B in {2,3}. min(r_A, r_B) = 2: deg4 if eps <= 0.0023 for that context (R56-SMALL); else OPEN (numerically the tail
          max-min is 0.5236 < 7/12, decreasing in eps: R56-MONO). r_A = r_B = 3: OPEN, and the tail numbers alone cannot help:
          numerically up to 0.6607 > 7/12 for the rank-three tail with six trine planes (entry 5).
 n_t = 5: r in {2,3,4}. min rank 2: deg4 if eps <= 0.0012 (R56-SMALL); else OPEN. Ranks >= 3: OPEN.
 n_t <= 4: both ranks >= 3: OPEN (method blocked as for r = 3 unless the degree bound tr|Y_X| > 7/12 is raised above the tail max-min).

### entry 7 (07:00 UTC) R56-DUAL: exact Lagrangian bound for the tilted tail (PROVED) -- the formula a full B&B would use
Setting of entry 3, |B| = 10. Let W = sign(Y_C^A) on A_R = U_1 (+) L, W_LL = P_L W P_L (a Hermitian contraction on L), W_B = sign of
P_B1 P_C1 P_B1 - 1/4 on B1, Lam_1 = J J^* P_B1 + P_B1 J J^* (on R1), X = (sqrt3/4) Gamma. Then for every mu >= 0
  D_AC + D_BC <= tr(J W_LL J^* + W_B - mu Lam_1)_+ - mu (1/4 + 3 eps/4) + tr(W_LL (4X^*X - 1/4)) + 2 ||X (1 - W_LL^2)^{1/2}||_1 - tr(W_B)/4,
where J W_LL J^* etc. act on R1 and tr(.)_+ is taken on R1. In particular the U_1-coupling costs nothing along eigenvectors of
W_LL with eigenvalue +-1.
PROOF. D_AC = tr(W Y_C^A) = tr(W_LL H_C) - 2 Re tr(W_ML X^*) (entry 3(d): the U_1-block of Y_C^A is 0, the off-diagonal block -X).
 The L-input column (W_ML; W_LL) of the contraction W satisfies W_ML^*W_ML <= 1 - W_LL^2, so W_ML = K (1 - W_LL^2)^{1/2} with ||K|| <= 1
 (Douglas), and |tr(W_ML X^*)| <= ||X (1 - W_LL^2)^{1/2}||_1. H_C = 4X^*X + J^* P_C1 J - 1/4, so tr(W_LL H_C) = tr(W_LL(4X^*X - 1/4))
 + tr(J W_LL J^* P_C1). D_BC = tr(W_B P_C1) - tr(W_B)/4 (W_B supported on B1). With Q_1 = P_C1 (0 <= Q_1 <= 1 on R1) and
 tr(Lam_1 Q_1) = 2 tr(P_L P_B1 P_C1) = -1/4 - 3eps/4 (entry 3(c); P_L P_B1 P_C1 P_L = J^* P_B1 P_C1 J): tr(M Q_1) <= tr(M)_+ for
 M = J W_LL J^* + W_B - mu Lam_1, and add mu tr(Lam_1 Q_1). QED
 Parameter count for a box search (m = 1): cosines k8, k9 of (range J, B1) plus the eigenbasis of J^*J (= 1 - Gamma^*Gamma, one tilt
 gamma and 2 angles), W_LL (2 eigenvalues + 2 angles), W_B (2 angles): about 11 real parameters -- too many for the plain bisection
 of round 6 in this session; not attempted.

### entry 8 (07:05 UTC) further checks; attempt to lower the TAIL3 threshold
* check_dual56.py: R56-DUAL on 18 synthetic models (m = 1, 2; dim C1 = 2, 3, 4) x 7 multipliers mu in {0,...,30}, with the true sign
  operators: min(bound - (D_AC + D_BC)) = 7.7e-2 >= 0; the Douglas coupling inequality |tr(W_ML X^*)| <= ||X(1-W_LL^2)^{1/2}||_1:
  min(rhs - lhs) = -1.1e-16 (rounding). PASS.
* check_tail3le.py (scope of R56-TAIL3LE: Q a general contraction, inequality constraint Re tr(P_A P_B Q) <= -1/8; 18 local SLSQP
  maximisations of min(D_AB, D_AC, D_BC)): best 0.5269 < 0.54. Consistent with the certificate (and with round 6: 0.5236-0.527).
* Re-ran the verified interval B&B (round6/verify-rank2/ref_bb_iv.cpp, compiled here with -O2 -ffp-contract=off): tau = 0.54 sign
  types (+,+), (r,+) PROVED again in < 0.1 s (control). Lower threshold tau = 0.53 (target 1.0599): (+,+), (r,+), (+,r) PROVED;
  (r,r) at 0.53 and at 0.535 running (bb_053_rr.log, bb_0535_rr.log; 1500 s limit). If they close, R56-SMALL improves to
  eps <= 0.00343 (0.53, m = 1) -- a marginal gain only: the uniform method is capped below the tail max-min 0.5236, i.e. at
  eps < 0.0045 (m = 1), so it can never reach the window up to 0.185 (DEAD END for closing the window).
* opt_eps.py for n_t = 5 (m = 2, k = 2, 15 starts): eps = 0.002: 0.5231; 0.01: 0.5213; 0.03: 0.5173; 0.08: 0.5114; 0.15: 0.5091
  (opt_eps_m2.log). Again decreasing in eps, maximum at eps = 0 (0.5236).

### entry 9 (07:07 UTC) where the tail optimum sits (NUMERICAL, guidance) -- why the sqrt(eps) loss is not seen
opt_eig.py (opt_eps.py + eigenvalues at the best point): at eps = 0 the max-min configuration (0.5236) has ALL THREE compressions
with the same spectrum {-0.2035, +0.3201} (cos^2 = 0.0465 and 0.5701; 0.2035 + 0.3201 = 0.5236), at eps = 0.03: H_C {-0.199, 0.280},
H*_B {-0.193, 0.289}, BC {-0.195, 0.321}. So near the optimum no compression has a half-cosine (|eigenvalue| >= 0.19), and by
R56-BLOCK the coupling loss there is <= 2 tr(X|H|^{-1}X^*) <= (3/8) eps / 0.19 ~ 2 eps: first order, competing with the first-order
constraint gain (constraint -1/8 - 3eps/8). This explains the observed decrease (R56-MONO) and suggests a two-regime proof:
(i) all tail eigenvalues |lambda| >= eta: loss <= (3/8)eps/eta (+ (3/4)eps for AB) -> R56-SMALL-type closure up to
eps ~ 0.0433/((3/8)/eta + 3/4) (= 0.0096 for eta = 0.1); (ii) some |lambda| < eta: a TAIL3LE run with that extra box constraint
(its max-min should be well below 0.5236). Even so this only reaches eps ~ 0.01; the window up to 0.185 needs the R56-DUAL B&B.

### entry 10 (07:12 UTC) tilt scans for |C| = 11, 12 (NUMERICAL, guidance)
opt_eps.py with dim C1 = k = 3 (|C| = 11) and k = 4 (|C| = 12), 10-12 local starts per point (opt_eps_k34_m1.log, opt_eps_k34_m2.log):
 n_t = 6: k = 3: eps = 0: 0.5269; 0.01: 0.5224; 0.05: 0.5109; 0.15: 0.4946.  k = 4: identical values (0.5269, 0.5224, 0.5109, 0.4946).
 n_t = 5: k = 3: 0.01: 0.5224; 0.05: 0.5142; 0.15: 0.5091.  k = 4: 0.01: 0.5224; 0.05: 0.5036 (fewer starts).
So for x in {10, 11, 12} the relaxed tail max-min is <= 0.527 at eps = 0 and decreases with eps: RK2-56DEG holds numerically with
margin >= 0.056 in the whole window (no sign of a sqrt(eps) increase).
Rank three, |C| = 12 (opt_r3.py 3 5 11 21 12): max-min again 0.6607 (all three equal), as for |C| = 10, 11.

### entry 11 (07:21 UTC) R56-TAIL3LE at tau = 0.535 (COMPUTER-ASSISTED) and the improved small-tilt range
ref_bb_iv.cpp (referee-verified interval code, compiled with its own line: g++ -O2 -ffp-contract=off), mode 3, tau = 107/200 = 0.535,
target 10699/10000 = 2 tau - 1e-4: (r,r) PROVED (interval arithmetic), 34702592 boxes, 16641084 certified, 713412 dropped, 0 failed
splits, max mu 679.5, 914 s (bb_0535_rr.log); (+,+) 132 boxes, (r,+) 870, (+,r) 870 PROVED (bb_0535_other.log); sign type -1 gives
D <= 1/2 < 0.535. By the same reading as entry 2, R56-TAIL3LE holds with tau = 0.535. ((r,r) at tau = 0.53: stopped by me at 07:21 after
17 min without closing -- inconclusive, proves nothing.)
R56-SMALL improved (same proof, 13/300 replaced by 7/12 - 0.535 = 29/600): cross-degree >= 4 is forced if
(sqrt3/2) sqrt(m eps) + (3/4) eps <= 29/600, i.e. eps <= 0.0028457 (n_t = 6), eps <= 0.0014863 (n_t = 5); safe fractions 1/360 and
1/680 (values 0.047727 and 0.048070 <= 0.048333, checked). Open window now 0.0028 < eps < 0.185 (n_t = 6), 0.0015 < eps < 0.185 (n_t = 5).

## FINAL REPORT (written 07:10-07:20 UTC)

### Outcome
RK2-56DEG is NOT proved in full; it is proved for small tilt and reduced to an explicit window. What is new and checked:
1. R56-TAIL3LE (COMPUTER-ASSISTED, by the referee-verified interval code ref_bb_iv.cpp, re-read): the two-dimensional tail lemma
   RK2-TAIL3 holds with "Re tr(P_A* P_B* Q) <= -1/8" and any contraction 0 <= Q <= 1 (thresholds 7/12, 0.55, 0.54, and 0.535:
   new run here, entry 11).
2. R56-STR (PROVED): exact structure of the tail for r = 2, n_t = 7 - m (m = 1, 2): A_R = U_1 (+) L, the near-trine planes, the
   tilt map Gamma: L -> C^m with Gamma^*Gamma + J^*J = 1, eps = tr Gamma^*Gamma = (16/3)||kappa||_HS^2, the constraint
   tr(P_L P_B1 P_C1) = -1/8 - (3/8) eps, and the block forms Y_B^A = [[0, X],[X^*, 4X^*X + H*_B]], Y_C^A = [[0,-X],[-X^*, H_C]],
   Y_C^B ~ P_B1 P_C1 P_B1 - 1/4 (X = (sqrt3/4) Gamma).
3. R56-RED + R56-LOSS (PROVED): the triple (L, B1, Pi_C) satisfies R56-TAIL3LE; D_BC is exact; D*_AC <= D_AC <= D*_AC + 2||X||_1,
   D_AB <= D*_AB + 2||X||_1 + (3/4) eps, ||X||_1 <= (sqrt3/4) sqrt(m eps).
4. R56-SMALL (COMPUTER-ASSISTED): positive (10,10,x), x <= 12, A a 10-event context with r = 2, n_t = 7 - m in {5,6}: if
   (sqrt3/2) sqrt(m eps) + (3/4) eps <= 29/600 (eps <= 0.0028457 for n_t = 6, eps <= 0.0014863 for n_t = 5; with tau = 0.535,
   entry 11; with 0.54 it is 13/300, eps <= 0.002307 / 0.001200) then some event has >= 4
   neighbours in another context. With RK2-56(d) (eps >= 0.18484 => some B-C degree >= 4) the OPEN WINDOW is
   0.0028 < eps < 0.185 (n_t = 6), 0.0015 < eps < 0.185 (n_t = 5).
5. R56-BLOCK (PROVED): tr|[[0,X],[X^*,H]]| <= tr|H| + 2||X P_s||_1 + 2 tr(X P_b |H|^{-1} P_b X^*): the sqrt(eps) loss only occurs
   along near-half cosines. R56-DUAL (PROVED): the exact Lagrangian bound for the tilted tail (the formula for a future B&B).
6. R56-NT (PROVED): n_t is common to the contexts; status table of (r_A, r_B, n_t) in entry 6.
7. Numerics (guidance): tail max-min for r = 2, n_t = 6, 5 is 0.5236 at eps = 0 and DECREASES in eps (0.4946 / 0.5091 at
   eps = 0.15); at the optimum all compressions have spectrum {-0.2035, 0.3201} (no half-cosines), so the sqrt(eps) loss is
   inactive (R56-MONO conjectured). Rank three: tail max-min 0.6607 > 7/12 (n_t = 6), so RK2-DEG+ at 7/12 plus tail lemmas
   cannot exclude r = 3; a degree bound tr|Y_X| > 0.661 would be needed.

### Claims (id, status)
R56-TAIL3LE COMPUTER-ASSISTED | R56-STR PROVED | R56-RED PROVED | R56-LOSS PROVED | R56-BLOCK PROVED | R56-SMALL COMPUTER-ASSISTED |
R56-DUAL PROVED | R56-NT PROVED | R56-NUM NUMERICAL | R56-MONO CONJECTURE | R3-NUM NUMERICAL | RK2-56DEG CONJECTURE (open window).
(Proofs: entries 2-4, 6, 7; checks: check_str.py, check_dual56.py, check_tail3le.py, opt_*.py; logs *.log in this folder.)

### What remains (precise)
(10,10,x), x <= 12, positive, all cross-degrees <= 3 assumed:
 n_t = 8 excluded (Thm 3.76(a)); n_t = 7 excluded (RK2-DEG3, Cor 3.85).
 n_t = 6: r_A, r_B in {2,3}; if some 10-event context has r = 2 it must have 0.0028 < eps < 0.185 (open); r_A = r_B = 3 open
   (method blocked: tail max-min 0.6607 > 7/12).
 n_t = 5: r in {2,3,4}; a rank-2 10-event context must have 0.0015 < eps < 0.185 (open); ranks >= 3 open.
 n_t <= 4: ranks >= 3 open.

### Dead ends
* Uniform perturbation from n_t = 7 (compare with the eps = 0 tail): loses 2||X||_1 = O(sqrt eps) while the constraint gains only
  O(eps); capped below the tail max-min 0.5236, i.e. it can never go beyond eps ~ 0.0045 even with a sharper certificate.
* The sum form of TAIL3 gives the same threshold (the AB loss is binding).
* Relaxing Q to an arbitrary contraction on all of R (forgetting the near-trine planes): the near-trine plane has cosines^2 1, 1/8,
  1/8 with A, B, C-type parts and adds to the D's.
* Role swaps in TAIL3LE ((B1, C1, P_L) etc.): the same sqrt(eps) coupling through U_1 reappears.
* O(eps) slack identities for (A,B), (A,C): give eps-bounds of the size of RK2-56(d) only.
* For r = 3: tail numbers at threshold 7/12 (numerical max-min 0.6607); the DUAL bound (3/4)(1 - def) cannot reach 0.661.
* Replacing B1 by B** = ran(Pi_B P_L) (so that P_L P_B** P_L = P_L Pi_B P_L, no (3/4)eps loss in AB): the BC number then drops by
  O(eps) (B** has components along the b_k, whose C-cosine^2 is exactly 1/4) and the U_1-coupling loss 2||X P_s||_1 stays. Any
  comparison with a 2-dimensional TAIL3 loses order sqrt(eps) when an L-compression has a near-half cosine (R56-BLOCK is sharp there:
  [[0,x],[x,0]] has trace norm 2|x|), so the window cannot be closed by perturbation; it needs the (2+m)-dimensional problem.

### Next ideas
1. B&B on R56-DUAL (entry 7) for eps in [0.002, 0.185]: about 11 real parameters for m = 1 (k8, k9, tilt gamma and the orientation
   of Gamma, W_LL, W_B); use the symmetry of the optimum (all three compressions with spectrum {-0.2035, 0.3201}) and the fact that the
   tail max-min decreases in eps (R56-MONO) to prune; a coarse grid in eps suffices because all quantities are Lipschitz in Gamma.
2. Two-regime small-tilt proof (entry 9): eigenvalues of the tail compressions away from 0 => loss O(eps) by R56-BLOCK; near-half
   cosine regime => TAIL3LE with an extra box constraint (expected max-min well below 0.5236). Reaches eps ~ 0.01 only.
3. Raise RK2-DEG+: the referee's event-level numerics (ref_pairs.py: min tr|Y_X| = 0.832 random, 0.771 planted (4,6), degrees <= 3)
   suggest tr|Y_X| >= 0.77 under degrees <= 3. A proved bound tau_deg > 0.661 would (a) make the rank-three tail (max-min 0.6607,
   R3-NUM) usable, given a 3-dimensional TAIL3-type certificate with constraint -1/4; (b) extend R56-SMALL to
   (sqrt3/2) sqrt(m eps) + (3/4) eps <= tau_deg - 0.54 (eps <= 0.0496 for tau_deg = 0.77, m = 1) and shrink the RK2-56(d) end.
4. Symmetric subcase r_A = r_B = 2, n_t = 6 (both 10-event contexts tilted): two near-trine planes, one per context, coupled through
   the same R1; the two tilts eps_A, eps_B both enter the constraint, perhaps giving a contradiction for eps_A + eps_B large.
5. Rank three with n_t = 6 first (all of U trine, no tilt): the tail problem is 3-dimensional with constraint -1/4 and no coupling
   loss; a certificate "not all three >= tau" for tau slightly above 0.661 is the natural target once DEG+ is raised.

### Files (all in round7/rank56)
NOTES.md (this log); check_str.py (R56-STR/LOSS/BLOCK checks); check_dual56.py (R56-DUAL); check_tail3le.py (+ .log; scope of
TAIL3LE); opt_eps.py, opt_eig.py, opt_nt_r6copy.py, opt_r3.py (guidance optimisations; logs opt_*.log); ref_bb_iv (binary of
round6/verify-rank2/ref_bb_iv.cpp) with logs bb_0535_rr.log, bb_0535_other.log, bb_half_110_rr.log (time limit, inconclusive).
END OF REPORT (07:22 UTC).
