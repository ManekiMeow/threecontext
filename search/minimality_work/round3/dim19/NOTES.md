# round3/dim19 NOTES (running log; newest entries at the bottom)

Direction: DIMENSION 19 BY POINTWISE LINEAR ALGEBRA (continuation of round2/dim19/NOTES.md, entries 0-3 there
are referred to as R2-0 .. R2-3). Target: no realization in d = 19 (contexts (10,10,10)) or strong new constraints.

## entry 0: setup
Read CONTEXT2.md, CONTEXT3.md, exclusions/13 (full), round2/dim19/NOTES.md, exclusions/01, 02, 03, 06,
RESULTS.md sec 3. Working folder created. Scripts: small, OMP_NUM_THREADS=1.

## entry 1: d = 19 coordinates and first observations (status in brackets)
Notation: pair (X,Y) of 10-contexts in d = 19: C^19 = C psi (+) sum_j span(u_j, v_j) (nine blocks, <u_j|v_j> = k_j in (0,1)),
O_XY = U_X diag(1,k) U_Y^* (U_X = [s_X, e_1..e_9] unitary). For w in the third context W: p_w = |N_X(w)|, q_w = |N_Y(w)|.
* O1 [proved, d=19]: O_XY invertible, so a p x q zero block needs p + q <= 10; hence p_w + q_w <= 10 for every w,
  dim V_w = p_w + q_w - 1 <= 9 (V_w = orthogonal complement of the non-neighbours in X u Y).
* O2 [proved, any d]: for w in W: 1 >= ||Pi_X g_w||^2 + ||Pi_Y g_w||^2 + ||Pi_Y Pi_X g_w||^2.
  Proof: g_w - Pi_X g_w is orthogonal to S_X, so ||g_w - Pi_X g_w||^2 >= ||Pi_Y g_w - Pi_Y Pi_X g_w||^2, and
  Pi_Y g_w (in span N_Y(w)) is orthogonal to Pi_Y Pi_X g_w (in span(Y \ N_Y(w)), since O_XY[N_X(w),N_Y(w)] = 0).
  In d = 19 the exact form is 1 = c_w + sum_j (|a_j|^2 + |b_j|^2 - 2 k_j Re(conj(a_j) b_j))/(1 - k_j^2),
  a_j = <u_j|g_w>, b_j = <v_j|g_w>, together with the complex triangle condition c_w + sum_j k_j conj(a_j) b_j = 0.
* O3 [proved, any d; numerically checked, cyc_eigs.py]: X_A = O_AB O_BC O_CA (matrix of Pi_A Pi_B Pi_C on S_A) has zero
  diagonal, X_A s = s, and on A' it is the compression K_A of B'C'. Its Hermitian part is (A'E^2A' - A'/4)/2, so
  W(K_A) lies in the strip -1/8 <= Re z <= (||E Pi_A||^2 - 1/4)/2, which is <= 0 when |A| = 10 (||E Pi_A||_F^2 = 1/4).
  So the nine non-trivial eigenvalues zeta of X_A satisfy Re zeta in [-1/8, 0], sum zeta = -1. (Trace-level; only a
  repackaging of GF: Herm(X_A) = T/2 with T_aa' = <g_a|Pi_B Pi_C + Pi_C Pi_B|g_a'> = y_a^* y_a' / 4.)
  Checked on all 7 realizations: min Re = -0.125 exactly for blow-ups/H33, (10,11,29) 10-context: Re in [-0.1198,-0.1024].
* Degree-1 events (N_B(a) = {b}): <g_a|g_b> = s_a/s_b, Pi_B g_a = (s_a/s_b) g_b, A'g_a = (s_a/s_b) (Pi_B|_{A'})^{-1} B'g_b;
  c_a <= c_b, and (edge formula + ||E g_b||^2 = (1-9c_b)/4) c_a <= c_b (1-9c_b)/(1-3c_b)^2 <= 1/24. [proved, any d for the
  last bound? -- the edge-formula bound uses only the edge formula, any d.]
* No example has a cross-degree 1 (degtypes.py): minimum cross degree is 2, attained only next to large contexts.

## entry 2: identity I1, the operator D_AB, and degree-1 events (checked: check_I1.py, check_D.py, check_O2.py)
* O2 checked on all 7 realizations (min slack 0.045); also the corollary 1 >= c_w (1/m_X + 1/m_Y + 1/(1-m_X))
  (m_X = X-neighbourhood mass of w; proof: c_w <= m_X ||Pi_X g_w||^2, c_w <= m_Y ||Pi_Y g_w||^2,
  c_w <= (1-m_X) ||Pi_X Pi_Y g_w||^2 by Cauchy-Schwarz on the supports, then O2 with X,Y swapped). [proved, any d]
* I1 [proved, any d; checked to 2e-15 on all 7]: for a in A and another context B (third C), with h = Pi_B g_a,
    L_a := sum_{b != b' in N_B(a)} conj(O_ba) O_b'a T_bb'  (T_bb' = <g_b|Pi_A Pi_C + Pi_C Pi_A|g_b'>)
         = (9/4)c_a + ||E h||^2 - ||h||^2/4 = (1/4)||(1-Pi_B) g_a||^2 - ||E g_a||^2 + ||E Pi_B g_a||^2.
  Proof: L_a = <h|Pi_A Pi_C + Pi_C Pi_A|h> (T_bb = 0 by triangle-freeness); Pi_A Pi_C + Pi_C Pi_A = 2P + A'C' + C'A';
  for u in B': ||E u||^2 = <u|A'C' + C'A'|u> + ||u||^2/4 (E u = (A' + C' - 1/2) u); <psi|h> = s_a; Lemma 1.1 for a.
  Equivalent form: L_a = <a'|D_AB|a'>, a' = A'g_a, D_AB := A'QA' - A'B'QB'A' on A', Q = 1/4 - E^2;
  also <v|D_AB|v> = -2 Re <(1-B')v | A'C'B' v> for v in A' (expand with u = B'v, r = v - u).
* Consequence [proved, any d]: if some a has N_B(a) = {b} then L_a = 0, i.e. <a'|D_AB|a'> = 0 (a' is determined by b
  in d = 19: a' = (s_a/s_b)(B'|_{A'})^{-1} B'g_b). So D_AB positive definite on A' forbids A-events of B-degree 1.
  Also D_AB >= (1 - k_max(A,B)^2)/4 - lambda_max(A'E^2A') (from Psi_A >= 1/4 - lambda_max, Psi_B(u) <= ||u||^2/4).
* Numerics: L_a = R_a > 0 for every event of every example (min 0.024). D_AB is positive definite in all examples whenever
  |A| <= 11 (min eigenvalue 0.10 for the 10-context of (10,11,29), 0.103 for (11,11,16)) but NOT in general
  (-0.054 when A is the large third context). So "D_AB > 0 for |A| = 10" is a conjecture (numerical evidence only).

## entry 3: THEOREM A1 (aligned d = 19: every cross-degree >= 2) [proved; d=19-specific, derived twice]
Setting: C^19 = C psi (+) T_1 (+) ... (+) T_9, dim T_j = 2, and S_k = C psi (+) span{alpha^k_j : j} with unit
alpha^k_j in T_j (k = A,B,C) ("aligned"; by Prop 3.12 this holds iff E^2 commutes with the three projections, and it
holds whenever sigma_XY = 0 for some pair: the slack identity then gives Pi_Z m_j = m_j, so S_Z = C psi (+) span(m_j)).
Claim: no event has exactly one neighbour in another context.
Proof. Let a in A, N_B(a) = {b}. Then Pi_B g_a = <g_b|g_a> g_b and s_a = <psi|Pi_B g_a> gives Pi_B g_a = (s_a/s_b) g_b.
Write g_a = s_a psi + sum_j e_j alpha_j, g_b = s_b psi + sum_j f_j beta_j (alpha = alpha^A, beta = alpha^B). Each T_j
reduces all three projections and Pi_B alpha_j = x_j beta_j, x_j = <beta_j|alpha_j>, |x_j| < 1 (S_A cap S_B = C psi).
So e_j x_j = (s_a/s_b) f_j for all j. On T_j, E = sum_k P_{alpha^k_j} - 3/2 is traceless, so E^2 = rho_j^2 there and
Lemma 1.1 reads, for every event with block coefficients eta_j: sum_j t_j |eta_j|^2 = 2c, t_j := 1/4 - rho_j^2.
Summing ||E g_a||^2 over the 10 events of A (coefficient matrix unitary) gives sum_j rho_j^2 = 1/4, so t_j >= 0.
Let J0 = {j : x_j = 0}; there f_j = 0. Then
  2c_a = sum_j t_j |e_j|^2 >= sum_{j not in J0} t_j (c_a/c_b)|f_j|^2/|x_j|^2 >= (c_a/c_b) sum_j t_j |f_j|^2 = 2c_a,
so equality holds: t_j |f_j|^2 (1/|x_j|^2 - 1) = 0 for every j not in J0, hence t_j f_j = 0 for all j, and
2c_b = sum_j t_j |f_j|^2 = 0, contradicting c_b > 0 (all events of (10,10,10) have positive probability). QED
Second derivation (operator form): with Q = 1/4 - E^2 commuting with B' (aligned), D_AB = A'(1-B')Q(1-B')A' which is
positive definite on A' (Q = t_j > 0 on blocks where it matters), so entry 2's consequence applies.
Corollary: in d = 19, if sigma_XY = 0 for one pair (or E^2 is scalar), every cross-degree is >= 2.
(Cannot be tested on the examples, which are not aligned nine-block triples; the identities used, Lemma 1.1 and I1,
are tested in entry 2.)

## entry 4: clean form of D_AB in d = 19 (principal coordinates) [proved, d=19]
With (u_j, v_j, k_j) the principal data of (A,B), K = diag(k_j), W := [<u_j|C'|v_k>] (9x9, so W = K Omega' with Omega'
the transfer matrix of Lemma 3.11), and Psi = 1/4 - E^2:
  Psi^{uu} := [<u_j|Psi|u_k>] = -(WK + KW^*),  Psi^{vv} := [<v_j|Psi|v_k>] = -(KW + W^*K).
(Proof: E = J_AB + C' - 1/2 with J_AB = A' + B' - 1, J_AB u_j = k_j v_j, J_AB v_j = k_j u_j, J_AB^2 = k_j^2 on block j,
(C' - 1/2)^2 = 1/4, so Psi = -J_AB^2 - {C' - 1/2, J_AB}.) Hence:
  GF for A (Psi >= 0 on A')  <=>  Herm(K^{-1} W) <= 0;   GF for B  <=>  Herm(K W) <= 0;   Re tr(KW) = -1;
  the degree-1 obstruction matrix  K^{-1}Psi^{uu}K^{-1} - Psi^{vv} = -2 Herm((K^{-1} - K) W).
So "no degree-1" would follow from Herm(D W) < 0 for D = K^{-1} - K, while GF gives it only for D = K^{-1} and D = K
(the admissible D form a convex cone; K^{-1} - K is a difference, not a positive combination). In the aligned case W
is diagonal with Re W_jj < 0, so every positive diagonal D works.

## entry 5: checks of entry 4, and "D_AB > 0 for d = 19" REFUTED at the subspace level (check_W.py, sample_D*.py)
* check_W.py: Psi^{uu} = -(WK + KW^*), Psi^{vv} = -(KW + W^*K) hold to 1e-15 for every pair of every example (the
  derivation only uses block vectors, so it is valid in any d). Herm((K^{-1} - K)W) is negative definite for all pairs
  of the examples except the (11,29) pair of (10,11,29) (max eigenvalue +0.002).
* Valid d = 19 subspace triples = three pairwise complementary 9-dim subspaces of C^18 with Re tr(A'B'C') = -1 (this
  single equation is equivalent to each budget tr(k'E^2) = 1/4, and then GF (k'E^2k' <= 1/4) is automatic). Note
  Re tr(A'B'C') >= -9/8 with equality iff E = 0 (all-trine), so valid triples are moderate perturbations of the trine.
  sample_D.py (2400 random full-rank perturbations): D_AB always PD (min eig 0.080), lambda_max(A'E^2A') <= 0.104.
  sample_D2.py (3600 low-rank perturbations): 8 cases with D_AB NOT PD (min eig -0.025), all with
  lambda_max(A'E^2A') > 0.2 (near rank-one Omega). So positivity of D_AB is not a consequence of the subspace geometry;
  excluding degree-1 events in general needs event-level information or a bound on lambda_max(Omega).
  Proved sufficient condition (entry 2): lambda_max(Omega_A) < 1 - k_max(A,B)^2 (Omega_A = 4 E Pi_A E) => D_AB > 0 =>
  no A-event of B-degree 1.
