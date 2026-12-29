# round8 / h8close -- NOTES (running log)

START: 2026-12-25 12:03:39 UTC
DEADLINE (90 min working time): 2026-12-25 13:33:39 UTC

Direction: exclude eight common trine planes in (10,11,11) (H8).

## Log
- 12:04 created folder; reading CONTEXT2..8, exclusions/13, round7/eight3.
- 12:22 read everything (CONTEXT2-8, exclusions/13 3.68-3.76, 3.86, 3.101-3.104, 01 Thm 3.1 + stability remark, 03 Cor 3.2,
  round7 eight3 NOTES + VERDICTS). Notation as in eight3: y_a = (3s_a, lam_a), xt_x = (s_x, phi_x), t_x = (a_x, b_x) (tail
  coordinates of g_x in X_R), u_x = t_x^* G_X t_x, G_X = [[1, 2 sqrt(nu)chi],[2 sqrt(nu) chi, 1]], sum_X t t^* = I_2.
- 12:22 entry 1 (PROVED). H8-PHI0: in H8, phi_x != 0 for every x in Y u Z.
  Proof: column identity (Prop 3.86(d)): c_x(n_x - 3 - U_x) + (1 - U_x)Phi_x^2 = chi B_x Phi_x. If Phi_x = 0 then
  n_x - 3 = U_x in [0,1], so (n_x, U_x) = (3, 0) [three rigid A-neighbours] or (4, 1) [the six events of A outside N_A(x)
  are rigid]; both give >= 3 rigid events in A, against Theorem 3.1 (|Y| = 11).
- 12:22 entry 2 (PROVED, refinement of E8-DEG(iii)). With rho_a = |r_a|^2 = u_a/c_a = 9u_a/(1-u_a), N = N_X(a),
  m = m(N), Q = sum_N |phi_x|^2: (R) gives m = 1/3 + (Q - nu)rho/9 and PSD of Xi_N and of diag(1,omega) - Xi_N gives
  mQ >= (Q-nu)^2 rho/9, (1-m)(omega-Q) >= (Q-nu)^2 rho/9. With Q <= sum_N u_x = |N| - 9m: Q(1+rho) <= |N| - 3 + nu rho.
  So |N| = 2 forces nu_X rho_a >= 1, i.e. c_a <= nu_X/(1 + 9 nu_X) (better than c_a <= 1/12 iff nu_X < 1/3).
- 12:22 entry 3 (PROVED). K2-CLASSES: structure of H8 with two rigid events a1, a2 (k = 2), A_0 = A - {a1,a2}.
  For X in {Y,Z}: N_X(a1) cap N_X(a2) = {x0} with c_{x0} = 1/12, u_{x0} = 1/4; X_i = N_X(a_i) - {x0} has 3 events, mass
  1/4, u-sum 3/4; X_0 := X - N_X(a1) - N_X(a2) has 4 events, mass 5/12, u-sum 1/4, every c_x in (1/12, 1/9).
  Proof: 3.102(e) (|N_X(a_i)| = 4, mass 1/3) + Theorem 3.1 step 2 (common mass 1/12) + c_x < 1/9 on X (Cor 3.2):
  mass 1/12 needs >= 1 event, mass 1/4 needs >= 3; so 1 + 3 = 4 is forced; X_0 gets 11 - 7 = 4 events, mass 5/12,
  each > 5/12 - 3/9 = 1/12.
  Consequences (all PROVED):
  (a) triangle-freeness: G_YZ = 0 on ({y0} u Y_i) x ({z0} u Z_i), i = 1,2; so N_Z(y0) in Z_0, N_Y(z0) in Y_0,
      N_Z(Y_1) in Z_2 u Z_0, etc.
  (b) half-relations (rigid a: (Pi_Y + Pi_Z) g_a = (g_a + psi)/2): for y not adjacent to a_i,
      sum_{z in N_Z(a_i)} s_z G_yz = s_y/2. Hence: y in Y_1 has sum_{Z_2} s_z G_yz = sum_{Z_0} s_z G_yz = s_y/2 (so
      neighbours in Z_2 and in Z_0); y in Y_0 has sum_{Z_0} s_z G_yz = s_{z0} G_{y z0}; y0 has sum_{Z_0} s_z G_{y0 z} = s_{y0}.
  (c) for a in A_0: sum_{y in N(a) cap N(a_i)} c_y(3 + r_a conj f_y) = 1/4 ((T2) with a rigid partner), and
      sum_{y in N(a) cap Y_0} c_y(3 + r_a conj f_y) = 1/2 + [y0 ~ a] c_{y0}(3 + r_a conj f_{y0}).
  (d) every a in A_0 has a neighbour in Y_1, in Y_2, in Z_1 and in Z_2: N(a) cap N(a1) is non-empty (a1 isolated in
      D_Y, 3.102(a)) and = {y0} would give (1/12)(3 + r_a conj f_{y0}) = 1/4, i.e. f_{y0} = 0, against H8-PHI0.
  (e) every a in A_0 with u_a < 3/4 has a neighbour in Y_0 (else y0 ~ a and r_a conj f_{y0} = -9 with |f_{y0}|^2 <= 3
      (3.101(a)), so |r_a|^2 >= 27, u_a >= 3/4); same for Z_0.
  (f) n_{y0} >= 3 (by 3.101(a) at y0: sum_{N(y0) cap A_0} c_a(3 + r_a conj f) = 1/3 != 0); every y in Y_0 has
      n_y >= 3 (3.101(a): c_y > 1/12) and N_A(y) in A_0.
  (g) pigeonhole with (d): some y in Y_1 (and some in Y_2) has n_y >= 4, hence chi_Y B_y Phi_y > 0 (3.86(d)).
  HEURISTIC (not a proof): if Y_0 events were tail-free they would be rigid towards Z and two of them give a
  contradiction (2-subsets of the 3-sets Z_1, Z_2 with mass 1/6 always meet); the perturbative version fails: the tail
  errors are O(|t_y|) with constant ~2 while the slack is 1/18 (needs u_y < 1e-3).
- 12:26 entry 4 (PROVED; checked). YZ-CALC: the (Y,Z) pair calculus in H8 (any |Y|, |Z| with eight planes, r = 1).
  Tails t_y = coordinates of P_{Y_R} g_y (ONB yh1, yh2), t'_z likewise; C = [[0, tau_Z],[tau_Y, rho]] (C_ik = <yh_i|zh_k>),
  L_Y = (sqrt nu_Y, 0), L_Z = (sqrt nu_Z, 0), Gam = C + 2 L_Y L_Z^* (matrix of 1 + 2ll^*), Gam' = C - 2 L_Y L_Z^*, H = CC^*.
  (YZM) G_YZ + 2K_YZ = 3 s_Y s_Z^T + t^* Gam t' (rank <= 3; = E8-YZRANK), G o K = 0: Y-Z edge formula
        G_yz = 3 s_y s_z + t_y^* Gam t'_z on edges.
  (YZR) sum_{z in N_Z(y)} G_yz (s_z, t'_z^*) = (s_y, t_y^* C)   [expand psi, zh_k in the Z-basis; <g_y|zh_k> = (t_y^*C)_k].
  (YZDEG) m(N_Z(y)) = 1/3 - t_y^* Gam (C - Gam P_N)^* t_y/(9 c_y), P_N = sum_{N_Z(y)} t'_z t'_z^*  [eliminate
        p = sum_N s_z t'_z = (C - Gam P_N)^* t_y/(3 s_y) from the two components of (YZR)]. QUADRATIC in the tail of y:
        the analogue of E8-DEG; a tail-free Y-event would have Z-neighbourhood mass exactly 1/3.
  (YZT2) y != y': sum_{common Z-nbrs} G_yz G_zy' = (3/4)s_y s_y' + t_y^*(H - I/4)t_y'  [Pi_Y Pi_Z Pi_Y = P + (Pi_Y - P -
        P_{Y_R})/4 + P_{Y_R} P_{Z_R} P_{Y_R}].
  (YZSA) symmetric difference: (1/2)[9ss' + t^*(Gam Gam^* + I - Gam'Gam'^*)t'] = xi_y^* xi_y'/2 for |Y| = 11
        (xi_y = (3s_y, G_Y^{1/2} t_y), the unit vectors of 3.86(a)); the same number as the A-side symmetric difference.
  (YZ3P) one-sided: (9/4)ss' + (1/4)t^*t' + 2 t^* C L_Z L_Y^* t' (= (9/4)ss' + (1/4)t^*t' + sqrt(nu_Y)chi_Y conj(b_y)a_y').
  (YZSIGN) N = G - 2K = V_Y^*(1 - 2Pi_A)V_Z: N N^* = I - t^*(I - Gam'Gam'^*)t (1 - 2Pi_A maps the Y-line of each trine
        plane to minus its Z-line; identity on psi).
  CHECK check_yz.py (genuine twisted splits of H33, |X| >= 12, general tail dimension): all to <= 6.5e-15 (seeds 3, 11).
  Also checked there: (HALF) for rigid a (7e-16), (T2R) (1e-15), (RTAIL) sum_{N_X(a)} s_x t_x = 0 (1.7e-15),
  Theorem 3.1 common mass 1/12 (3e-16).  phi_x = 0 does occur in genuine realizations (8 rigid events), as it must.
- 12:30 entry 5 (PROVED). TAIL-COVER (robust covering in Y u Z; |t| = ||P_R g||, any H8):
  (i) y != y' in Y with no common Z-neighbour: |t_y||t_y'| >= s_y s_y'   [(YZT2) with zero left side; 0 <= H = CC^* <= I
      as C = (Gram of two orthonormal pairs) is a contraction, so ||H - I/4|| <= 3/4];
  (ii) N_Z(y) subset N_Z(y'): |t_y||t_y'| >= 3 s_y s_y'  [(YZ3P) with empty left side; ||I/4 + sqrt(nu_Y)chi_Y e2 e1^T|| <=
      1/4 + sqrt(nu_Y)chi_Y <= 3/4 because 2 sqrt(nu)chi <= nu + chi^2 = omega <= 1]; same for N_A(y) subset N_A(y')
      (the X-side Sperner equation (9/4)ss' + (1/4)t^*t' + sqrt(nu)chi conj(a_y) b_y' = 0 of eight3);
  (iii) y in Y, z in Z, not adjacent, no common A-neighbour: |t_y||t'_z| >= s_y s_z  [3.86(f): <P_R g_y|E|P_R g_z> =
      -(3/2)s_y s_z and E_R = ll^* + P_{Y_R} + P_{Z_R} - 3/2 has norm <= 3/2].
  (A-side disjointness is 3.101(f).) So events with small tails behave like rigid events for every covering relation;
  the integrality (mass) relations of Theorem 3.1, however, only hold up to errors LINEAR in the tails (partial sums),
  except the single-event masses: (YZDEG) and the column identity are QUADRATIC.
- 12:30 entry 6 (DEAD END, documented). Perturbative closing of k = 2: (1) Theorem-3.1/Cor-3.2 counting with the four
  near-rigid events of Y_0 (u-sum 1/4): single masses have quadratic errors, but the pair/half masses have linear errors
  of size ~ 1.4|t_y|/sqrt(g_-) against a slack 1/18; (2) the incidence count A_0 -> Y_0 (heuristic: each a in A_0 needs
  2 Y_0-neighbours, 3 if a ~ y0, total >= 17, while near-rigid Y_0 events have n_y <= 4, total <= 16): the lower bound
  fails exactly (a single Y_0-neighbour y is possible when u_a >= (1+2u_y)^2/((1+2u_y)^2 + 36u_y(1-u_y)), e.g. u_a >= 1/4
  for u_y = 1/4) and the upper bound needs small chi|t_y|; (3) the 3x3 block G[Y_1, Z_2] (B s = s/2, B^T s = s/2, zero
  rectangles from all eight a in A_0): consistent (e.g. B = I/2 with c_{y_i} = c_{z_i}).
- (clock check 12:38 UTC: entries 3-6 were first labelled 12:45/12:40/12:55/12:55 by mistake; corrected to the real
  times 12:22/12:26/12:30/12:30.)
- 12:38 entry 7 (PROVED; supersedes entry 2). H8-DEG2: for X in {Y,Z} and a in A with |N_X(a)| = 2:
  nu_X(2 - nu_X) rho_a >= 3, i.e. u_a >= 1/(1 + 3 nu_X(2 - nu_X)) > 1/4 and c_a <= nu(2-nu)/(3 + 9 nu(2-nu)) < 1/12.
  Proof. N = N_X(a), m = sum_N c_x, Q = sum_N |phi_x|^2, F = sum_N s_x conj(phi_x), U = sum_N u_x = |N| - 9m,
  rho = u_a/c_a, kappa = (nu - Q) rho. (R) (= E8-DEG) gives m = (3 - kappa)/9 and F = (nu - Q) conj(r_a)/3, so
  9|F|^2 = (nu - Q) kappa. Cauchy-Schwarz m Q >= |F|^2 becomes (3 - kappa)Q >= (nu - Q)kappa, i.e. 3Q >= nu kappa (*)
  [valid for every a, every X]. With |N| = 2: U = kappa - 1 and C8-F (|phi_x|^2 <= u_x) gives Q <= kappa - 1, so by (*)
  kappa(1 - nu/3) >= 1; and (*) with Q = nu - kappa/rho gives kappa <= 3 nu rho/(nu rho + 3). Hence
  3/(3 - nu) <= 3 nu rho/(nu rho + 3), i.e. nu rho (2 - nu) >= 3. Since 0 < nu < 1, nu(2 - nu) < 1, so rho > 3, u_a > 1/4.
  Corollary: at most three events of A have X-degree 2 (u_A sums to 1).
  CHECK (check_yz.py seeds 5, 7; all (a, N_X(a)) of genuine eight-plane pairs, 880 cases): m = (3 - kappa)/9 to 1.7e-14,
  nu kappa - 3Q <= 6.7e-14 (equality up to rounding at rigid a with Q = 0), Q - U <= 0. (No degree-2 event occurs there.)
- 12:38 entry 8 (PROVED). K2-DEG (k = 2, notation of entry 3; Y-statements also hold with Y <-> Z):
  (a) every a in A_0 has n_Y(a) >= 3 (by K2-CLASSES (d) it meets Y_1 and Y_2; if it had no further neighbour it would have
      no Y_0-neighbour and not be adjacent to y0, against (c): 0 = 1/2);
  (b) an a in A_0 without Y_0-neighbour is adjacent to y0 and has u_a >= 3/4 (K2-CLASSES (e)); so at most one a in A_0
      lacks Y_0-neighbours, and if a lacks Y_0-neighbours and a' lacks Z_0-neighbours then a = a';
  (c) an a in A_0 with exactly one Y_0-neighbour y has u_a > 1/4 if a is not adjacent to y0, and u_a > 25/133 if a ~ y0.
      Proof: real part of K2-CLASSES (c) with |c_y f_y| = s_y|phi_y| <= sqrt(u_y(1-u_y))/3 (C8-F), u_y < 1/4 (Y_0 has
      u-sum 1/4, no rigid Y-events), |f_{y0}|^2 <= 3 (3.101(a)). Case a !~ y0: |r_a| >= (1+2u_y)/(2 sqrt(u_y(1-u_y))),
      whose square is minimal (= 3) exactly at u_y = 1/4, so 9u_a/(1-u_a) > 3. Case a ~ y0: |r_a|(sqrt3/12 + sqrt3/12) >
      3/4 - (1-u_y)/3 >= 5/12, so |r_a|^2 > 25/12, u_a > 25/133.
  (d) Consequently (u-sum of A_0 is 1): at least 3 events of A_0 have >= 2 Y_0-neighbours, at least 6 if some event of
      A_0 has none; the A_0-Y_0 incidences are >= 11 (>= 13 in the second case). Upper bound only n_y <= 8: no contradiction.
  (e) sum_{Y_0} s_y t_y = s_{y0} t_{y0} and sum_{Y_0} s_y phi_y = s_{y0} phi_{y0} (RTAIL at a1, a2 + frame sum_Y s_y t_y = 0).
- 12:38 entry 9 (DEAD END, structural). In k = 2 the X_0 events are NOT near-rigid in any quantitative sense: their
  u-sum is exactly 1/4 (average u = 1/16, c ~ 5/48), while every stability version of Theorem 3.1 needs u < ~1e-3.
  For k <= 1 the A-, Y-, Z-deficits are even more spread. So stability (idea 4) cannot reach H8; only exact identities.
- 12:39 entry 10 (PROVED, elementary; a reformulation for later rounds). K2-RED (k = 2): trine-space reduction to C^6.
  In each trine plane fix unit vectors e_A, e_Y, e_Z of the three lines with mutual overlaps -1/2; write the trine
  components of g_a, g_y, g_z as alpha_a, beta_y, gamma_z in C^8. Then sum_A alpha alpha^* = sum_Y beta beta^* =
  sum_Z gamma gamma^* = I_8, |alpha_a|^2 = 8c_a, and G_ay = s_a s_y - <alpha_a|beta_y>/2 + conj(lam_a) sqrt(nu) a_y, so
  <alpha_a|beta_y> = -4 s_a s_y - 2 chi conj(lam_a) b_y on edges and 2 s_a s_y + 2 sqrt(nu) conj(lam_a) a_y off edges.
  Rigid a1, a2: <alpha_1|alpha_2> = -1/9 and <alpha_i|beta_y> = -(4/3)s_y or (2/3)s_y (y ~ a_i or not). With the ONB
  e+ = 3(alpha_1 + alpha_2)/sqrt14, e- = (alpha_1 - alpha_2)/sqrt2 of Omega = span(alpha_1, alpha_2):
  P_Omega beta_y = s_y p_cls with p = (-8, 0)/sqrt14 (y0), (-2/sqrt14, -sqrt2) (Y_1), (-2/sqrt14, +sqrt2) (Y_2), (4/sqrt14, 0)
  (Y_0); norms^2 32c/7, 16c/7, 16c/7, 8c/7; trace check 8/21 + (16/7)(1/2) + (8/7)(5/12) = 2 = dim Omega. For a in A_0:
  P_Omega alpha_a = -(2/sqrt14) s_a e+. The orthogonal parts form three Parseval frames of C^6: {alpha_a^perp}_{A_0} (8
  vectors, |alpha^perp|^2 = 54 c_a/7), {beta_y^perp}_Y, {gamma_z^perp}_Z (11 each), with
  <alpha_a^perp|beta_y^perp> = s_a s_y(-4 - k_cls) - 2 chi conj(lam_a) b_y on edges, s_a s_y(2 - k_cls) + 2 sqrt(nu) conj(lam_a) a_y
  off edges, k_cls = 8/7 (y0), 2/7 (Y_1, Y_2), -4/7 (Y_0); the same for (Y, Z) with the (YZM) tail terms.
  Not exploited further (no contradiction found in the time left).
- 12:44 entry 11 (PROVED; checked). COLB (column degree bound, any H8, any k). For X in {Y,Z} and x in X:
      n_x <= 3 + U_x + theta*_X u_x/c_x - (1 - U_x)|phi_x|^2/c_x <= 3 + U_x + 9 theta*_X u_x/(1 - u_x),
  theta*_X = theta_X := chi(sqrt(nu)/2 + chi)/(1 + 2 sqrt(nu) chi) <= 1/4 if chi_X <= 1/2, and
  theta*_X = 1/4 + (chi^2 - 1/4)/(1 - 2 sqrt(nu) chi) if chi_X > 1/2 (when 2 sqrt(nu)chi < 1).
  Proof. Column identity (3.86(d)) c(n - 3 - U) + (1 - U)|phi|^2 = chi conj(phi) b [the right side is <w|g_x> conj(phi)
  with w = 2 Pi_X Pi_X' l = chi xh_2; it is real]. With phi = sqrt(nu)a + chi b and the H8 formula u = t^*G_X t =
  |a|^2 + |b|^2 + 4 sqrt(nu) chi Re(conj(a) b) (dim X_R = 2, 3.86(a)/E8): chi conj(phi) b = u/4 - |a|^2/4 - (1/4 - chi^2)|b|^2.
  If chi <= 1/2 this is <= u/4 - (1/4 - chi^2)|t|^2 <= u[1/4 - (1/4 - chi^2)/(1 + 2 sqrt(nu)chi)] = theta u (|t|^2 >=
  u/(1 + 2 sqrt(nu) chi), top eigenvalue of G_X); theta is increasing in chi and = 1/4 at chi = 1/2. If chi > 1/2 it is
  <= u/4 + (chi^2 - 1/4)|t|^2 <= u/4 + (chi^2 - 1/4)u/(1 - 2 sqrt(nu) chi). Finally U <= 1 and c = (1 - u)/9.
  CHECKS: check_colb.py (synthetic H8 tail geometry, 400 models, r = 3,4,5, real/complex): G_X = 4<E xh_i|E xh_j> to
  2e-14; 2 P_X P_X' l = chi xh_2 (2e-16); 2P_X h = sqrt(nu) xh_1 + chi xh_2 (6e-15); theta <= 1/4; the quadratic form
  chi Re(conj(phi) b) - theta t^*G t is negative semidefinite (top eigenvalue <= -4.7e-6 over 441 cases with chi <= 1/2).
  The column identity itself was checked in round7 (check_sign.py) on genuine pairs; the u-formula needs |X| = 11 and so
  cannot be tested on genuine realizations (|X| >= 12 there; check_yz.py confirms its residual is O(1) there, as expected).
- 12:44 entry 12 (PROVED). K2-SUB: an explicit sub-case of k = 2 is excluded.
  THEOREM. Let H8 have k = 2 and let X in {Y,Z} satisfy theta*_X < 158/399 (e.g. chi_X <= 1/2, where theta*_X <= 1/4).
  For a in A_0 let d_a = |N_X(a) cap X_0|. Then D := sum_{a in A_0, d_a <= 1} (2 - d_a)(1 - u_a) >= 2 - 3 theta*_X, hence
  at least two events of A_0 have d_a <= 1, and each such event has u_a > 25/133. In particular the sub-case
      k = 2, theta*_X < 158/399 (e.g. chi_X <= 1/2) for some X, and at most one a in A_0 with u_a > 25/133
  (e.g. max_{A_0} u_a <= 3/16) is IMPOSSIBLE.
  Proof. Count the A_0-X_0 edges with weight 1 - u_a (by K2-CLASSES (f), N_A(x) is in A_0 for x in X_0):
     S := sum_{a in A_0} d_a (1 - u_a) = sum_{x in X_0} (n_x - U_x).
  Upper bound: COLB for each of the four events of X_0: n_x - U_x <= 3 + 9 theta* u_x/(1 - u_x); since u_x in (0, 1/4)
  with sum 1/4 and u/(1-u) is convex with value 0 at 0, the chord bound gives sum u_x/(1-u_x) <= 4(1/4)(1/3) = 1/3; so
  S <= 12 + 3 theta*.  Lower bound: sum_{A_0}(1 - u_a) = 8 - 1 = 7 (rigid events have u = 0, sum_A u = 1), so
  S >= 2*7 - D = 14 - D. Hence D >= 2 - 3 theta*.
  Size of single contributions: d_a = 0 forces a ~ x0 and u_a >= 3/4 (K2-CLASSES (e)), contribution 2(1 - u_a) <= 1/2;
  d_a = 1 forces u_a > 1/4 if a is not adjacent to x0 and u_a > 25/133 if a ~ x0 (K2-DEG (c)), contribution 1 - u_a <
  108/133. Since 2 - 3 theta* > 108/133 iff theta* < 158/399, one event cannot supply D: at least two events have
  d_a <= 1, each with u_a > 25/133 (the d_a = 0 event has u_a >= 3/4 > 25/133).
  Remarks. (1) With both chi_Y, chi_Z <= 1/2 the conclusion holds for Y and for Z. (2) The margin is large when the
  A_0-deficit is spread: if all d_a >= 2 then 14 <= S <= 12.75. (3) Remaining in k = 2: theta*_X >= 158/399 for both X
  (in particular chi_Y, chi_Z > 1/2), or two or more events of A_0 with u_a > 25/133 that have <= 1 X_0-neighbour.
- 12:45 entry 13 (PROVED). K2-SUB+ (sharpening, same setting, theta*_X < 1/3, e.g. chi_X <= 1/2):
  (i) no event of A_0 lacks X_0-neighbours (d_a >= 1 for all a in A_0);
  (ii) the number p_1 of events of A_0 with exactly one X_0-neighbour satisfies p_1 >= 2, and p_1 >= 3 if theta*_X <= 50/399;
  (iii) every x in X_0 has n_x in {3, 4}, n_x = 4 only if U_x >= 1 - 9 theta* u_x/(1 - u_x); |N_A(x0) cap A_0| <= 2.
  Proof. (iii): COLB with u_x < 1/4 gives n_x - U_x < 3 + 3 theta* < 4 and K2-CLASSES (f) gives n_x >= 3; at x0
  (u = 1/4): n_{x0} - 3 - U_{x0} <= 3 theta* < 1, so |N_0| = n_{x0} - 2 <= 2, N_0 := N_A(x0) cap A_0.
  (i): suppose d_{a*} = 0. Then a* ~ x0, r_{a*} conj f_{x0} = -9, u* >= 3/4 (K2-CLASSES (e)). By K2-SUB some a** != a* has
  d_{a**} = 1; u** <= 1 - u* <= 1/4, so a** ~ x0 (K2-DEG (c)), hence N_0 = {a*, a**} by (iii). 3.101(a) at x0:
  2/3 + c*(3 - 9) + c**(3 + r** conj f_{x0}) = 1, so r** conj f_{x0} = (1/3 + 6c*)/c** - 3 is real and > 133/36 - 3 = 25/36
  (c** = (1 - u**)/9 < 12/133 as u** > 25/133). The d = 1 equation of a** (K2-CLASSES (c)) with its X_0-neighbour y:
  c_y(3 + r** conj f_y) = 3/4 + r** conj f_{x0}/12; real parts and 3c_y < 1/3 give |r**| c_y|f_y| > 5/12 + 25/432 =
  205/432, while c_y|f_y| <= sqrt(u_y(1-u_y))/3 < sqrt3/12; so |r**| > 205/(36 sqrt3), rho** > 10.8, u** > 0.545 > 1/4:
  contradiction. (ii): with (i), D = sum_{d_a = 1}(1 - u_a) = p_1 - sum_{d_a=1} u_a >= 2 - 3 theta* and each u_a > 25/133,
  so p_1 (108/133) > 2 - 3 theta* (p_1 >= 2) and p_1 = 2 needs 50/133 < 3 theta*.
- 12:47 entry 14 (PROVED; addendum to K2-SUB+, same setting theta*_X <= 1/4, e.g. chi_X <= 1/2). Let m_4 = #{x in X_0 :
  n_x = 4} and H = sum_{d_a = 1} u_a (> 25 p_1/133). Then H(m_4 - 1) <= 3 theta* and m_4 = sum_{A_0} d_a - 12 >= 4 - p_1.
  Proof: by (iii), sum_{n_x = 4} U_x >= m_4 - 9 theta* sum u_x/(1-u_x) >= m_4 - 3 theta*; on the other hand an event with
  d_a = 1 contributes u_a to at most one U_x and any other event contributes at most m_4 u_a, so the sum is <= H +
  m_4(1 - H). Consequences: m_4 <= 2 always (p_1 = 2: H > 50/133 gives m_4 - 1 < 1.995; p_1 = 3: m_4 <= 2; p_1 >= 4:
  m_4 <= 1), so the A_0-X_0 edges number 12 + m_4 <= 14; if p_1 = 2 then m_4 = 2 and the six other events of A_0 have
  exactly two X_0-neighbours each.
  Also p_1 <= 4: an event with d_a = 1 not adjacent to x0 has u_a > 1/4 and at most two are adjacent to x0 (|N_0| <= 2),
  so p_1 = 5 would give H > 3/4 + 50/133 > 1. (So in the K2-SUB+ setting 2 <= p_1 <= 4, m_4 <= 2, H <= p_1 - 2 + 3 theta*.)
- 12:48 entry 15 (PROVED). K2-DREQ (k = 2, ANY chi): an a in A_0 not adjacent to x0 has d_a = |N_X(a) cap X_0| in
  {1,2,3,4}, and   d_a = 1 => u_a > 1/4;  d_a = 2 => u_a >= 1/64;  d_a = 3 => u_a > 25/124;  d_a = 4 => u_a >= 3/8.
  Proof: K2-CLASSES (c) for a !~ x0 reads sum_{y in N(a) cap X_0} c_y(3 + r_a conj f_y) = 1/2. With sigma = sum of the
  u_y over these d neighbours (sigma < 1/4 for d <= 3, = 1/4 for d = 4) the mass part is 3 sum c_y = (d - sigma)/3, so
  |r_a| sum c_y|f_y| >= |(d - sigma)/3 - 1/2|, and c_y|f_y| <= sqrt(u_y(1-u_y))/3 with (Cauchy-Schwarz)
  sum sqrt(u_y(1-u_y)) <= sqrt(d sigma - sigma^2). d = 2: |r_a| >= (1 - 2 sigma)/(2 sqrt(2 sigma - sigma^2)) >= 1/sqrt7;
  d = 3: |r_a| >= (3/2 - sigma)/sqrt(3 sigma - sigma^2) > 5/sqrt11 (decreasing in sigma); d = 4: |r_a| >= 9/sqrt15;
  d = 1 as in K2-DEG (c). Then u = rho/(9 + rho) with rho = |r_a|^2: 1/64, 25/124, 3/8.
  MEANING: X_0 events are 'almost 1/9-heavy' (c in (1/12, 1/9)), so the exact requirement sum 3c_y ~ 1/2 sits between
  one and two neighbours; light A_0-events must take exactly two X_0-neighbours, every other degree costs u_a ~ 1/5 or more.
  With Sigma_{A_0} u = 1 at most four events of A_0 have u_a > 25/124. Combined with COLB (theta* <= 1/4: A_0-X_0 edges
  <= 14) this gives p_1' + 2|N_0| - sum_{a in N_0} d_a >= 2 (p_1' = number of d = 1 events not adjacent to x0, each with
  u > 1/4): the k = 2, chi_X <= 1/2 case needs two heavy single-neighbour events or x0-adjacent events of X_0-degree <= 1.
  Not closed in the time available.
- 12:50 entry 16 (PROVED). K2-RESID (k = 2): further reduction of the K2-SUB+ residue.
  (a) (any chi) If N_0 = N_A(x0) cap A_0 = {a0} then d_{a0} >= 2. Proof: 3.101(a) at x0 gives c_{a0}(3 + r f_{x0}^*) = 1/3,
      so r conj f_{x0} = rho/3 (real); if d_{a0} = 1 with X_0-neighbour y, K2-CLASSES (c) gives c_y(3 + r conj f_y) =
      3/4 + rho/36, whose real part forces |r| sqrt3/12 > 5/12 + |r|^2/36, i.e. |r|^2 - 3 sqrt3 |r| + 15 < 0: impossible
      (discriminant 27 - 60 < 0).
  (b) (theta*_X < 1/6, e.g. chi_X < 1/3 roughly) If p_1 = 2 then exactly one d = 1 event lies in N_0 and theta*_X > 0.1459.
      Proof: H <= p_1 - 2 + 3 theta* = 3 theta* < 1/2 (K2-SUB). Both outside N_0: H > 1/2. Both in N_0: |N_0| = 2 and
      COLB at x0 gives H = U_{x0} >= 1 - 3 theta* > 1/2. One of each: H > 1/4 + 25/133 = 0.4380, so 3 theta* > 0.4380.
  (c) (theta*_X <= 0.1459) Then p_1 in {3, 4}, m_4 <= 1 (m_4 = 2 would need H <= 3 theta* < 75/133 < H), so the A_0-X_0
      edges number 12 + m_4 <= 13; for p_1 = 3: m_4 = 1 and the five events with d >= 2 have d = 2 exactly; for p_1 = 4:
      the four others have d = 2, except one with d = 3 if m_4 = 1; |N_0| = 1 is impossible for p_1 = 4 (all four d = 1
      events would lie outside N_0 by (a), H > 1).
  Not closed: p_1 in {3, 4} with heavy single-neighbour events (u > 1/4 or > 25/133) carrying u-sum > 0.56.

## FINAL REPORT (written 12:51 UTC; deadline 13:33:39)

### Outcome
H8 is NOT excluded. New exact results (all PROVED, all with complete proofs above):
* H8-PHI0 (entry 1): phi_x != 0 for all x in Y u Z (any k).
* H8-DEG2 (entry 7, supersedes entry 2): an A-event of X-degree 2 has u_a >= 1/(1 + 3 nu_X(2 - nu_X)) > 1/4; at most
  three such events; the exact inequality 3Q >= nu kappa holds for every (a, X).
* COLB (entry 11): column degree bound n_x <= 3 + U_x + 9 theta*_X u_x/(1 - u_x), theta*_X <= 1/4 when chi_X <= 1/2.
* k = 2 structure: K2-CLASSES (entry 3), K2-DEG (entry 8), K2-DREQ (entry 15: degree-cost table for A_0-events, any chi).
* EXCLUDED SUB-CASE, K2-SUB (entry 12): k = 2 with theta*_X < 158/399 (e.g. chi_X <= 1/2) for some X in {Y,Z} and at
  most one a in A_0 with u_a > 25/133 (e.g. max_{A_0} u_a <= 3/16) is impossible. Proof by a weighted edge count
  A_0 -> X_0: 14 - D <= S <= 12 + 3 theta*.
* Reductions of the rest of k = 2 with small theta*: K2-SUB+ (entries 13-14), K2-RESID (entry 16).
* (Y,Z) pair calculus YZ-CALC (entry 4) and robust covering TAIL-COVER (entry 5), checked on genuine realizations.
* K2-RED (entry 10): trine-space reduction of k = 2 to three Parseval frames in C^6 (reformulation).

### Remaining sub-cases (exactly)
| sub-case | status |
|---|---|
| k = 2, theta*_X < 158/399 for some X, <= 1 event of A_0 with u_a > 25/133 | EXCLUDED (K2-SUB) |
| k = 2, theta*_X < 1/3 for some X, >= 2 events of A_0 with u_a > 25/133 | OPEN; then no A_0-event lacks X_0-nbrs, 2 <= p_1 <= 4 single-X_0-neighbour events (u > 25/133; > 1/4 off x0), m_4 <= 2, A_0-X_0 edges <= 14, |N_A(x0) cap A_0| <= 2 |
| k = 2, theta*_X <= 0.1459 (chi_X below ~1/3) | OPEN, narrowest: p_1 in {3,4}, edges <= 13, all other A_0-events of X_0-degree 2 (one of degree 3 allowed if p_1 = 4) |
| k = 2, theta*_Y, theta*_Z >= 158/399 (both chi large) | OPEN; only K2-CLASSES/K2-DEG/K2-DREQ/K2-RESID(a) |
| k = 1 | OPEN (general facts: H8-PHI0, H8-DEG2, COLB, YZ-CALC, TAIL-COVER) |
| k = 0 | OPEN (same) |
| d = 20, 21, 22 | no d-specific argument; every sub-case above is open/excluded uniformly in d |

### Checks
* check_yz.py (genuine twisted splits of H33, rank one, eight planes, |X| >= 12; seeds 3, 5, 7, 11, 13): YZ-CALC
  identities (YZM, YZR, YZDEG, YZT2, YZSA, YZ3P, YZ3P-A, YZSIGN) to <= 6.5e-15; HALF, T2R, RTAIL, Theorem 3.1 common
  mass to <= 2.2e-15; H8-DEG2 ingredients (m = (3 - kappa)/9 to 1.7e-14, nu kappa - 3Q <= 6.7e-14, Q <= U); TAIL-COVER
  inequalities hold with margins >= 0.167 (i), 0.47 (ii); the identity behind (iii) to 1.3e-15 and ||E P_R|| <= 3/2.
  Log: check_yz.log (seeds 3, 11).
* check_colb.py (400 synthetic H8 tail geometries, r = 3, 4, 5, real/complex): G_X = 4<E xh_i|E xh_j> (2e-14),
  2 P_X P_X' l = chi xh_2, 2 P_X h = sqrt(nu) xh_1 + chi xh_2, theta <= 1/4 and the semidefiniteness behind COLB
  (top eigenvalue <= -4.7e-6). Log: check_colb.log.
* Not testable numerically: every statement that uses k = 2 or |Y| = |Z| = 11 together with GHZ (no such realization
  exists; genuine eight-plane realizations have 8 rigid events and |X| >= 12, synthetic ones have no GHZ condition).
  Those statements are proved by hand from identities that are checked (column identity: round7 check_sign.py; u-formula:
  3.86(a), synthetic G_X check above; (c)/T2R: check_yz.py).

### Dead ends
1. Stability of Theorem 3.1 (idea 4): in k = 2 the X_0 events carry u-sum exactly 1/4 (not small); any stability
   version needs u < ~1e-3; k <= 1 is even more spread. Explicit stability is irrelevant for H8.
2. Mass-weighted double counting (sum over A_0 of c_a x (c), sum over Y_0 of m(N_A(y)), etc.) is tautological: the
   leading terms cancel exactly (5/36 = 5/36); contradictions must use integrality (degrees), as in K2-SUB.
3. Perturbative Theorem-3.1 counting with tails (entry 6): errors linear in |t| against slack 1/18.
4. Pure zero-pattern arguments for G[Y_1, Z_2] (B s = s/2, B^T s = s/2): consistent (B = I/2).
5. TAIL-COVER norms are too crude to force common neighbours among Y_0 events (|t_y||t_y'| can be ~1/8 > 1/12).
6. Diagonal triangle-freeness <g_a|Pi_Y Pi_Z|g_a> = 0 is automatic given the H8 structure (checked by hand).

### Next ideas
1. Close k = 2 for small theta*: the residue (p_1 in {3,4}, edges <= 13, degree-2 light events) is a finite list of
   degree patterns forced by exact inequalities; use the d = 1 equations (r_a conj f_y = 1/(2c_y) - 3 real > 0 for every
   heavy event off x0, so all heavy events attached to the same y have r_a positively proportional to f_y) together with
   E8-DEG/H8-DEG2 (3Q >= nu kappa) for the heavy events and COLB at the n = 4 event.
2. Large chi in k = 2: replace COLB by the exact column identity plus the frame sum_X B_x^2 = 1 and the Z-side (YZDEG)
   for X_0 events; or use COLB for X = Y and X = Z simultaneously (theta*_Y and theta*_Z cannot both be large if
   nu_Y + nu_Z <= 1 and chi_X^2 <= 4 nu_X' (1 - nu_Y - nu_Z)/(1 - nu_X)).
3. k <= 1: COLB + H8-DEG2 + E8-FK (n_Y(a) + n_Z(a) <= 11) give degree windows on both sides; look for the analogue of
   the 'mass between one and two neighbours' mechanism of K2-DREQ for A-events whose neighbours have c close to 1/9.
4. Use K2-RED (Parseval frames in C^6 with class shifts) for a rank/dimension count of the X_0, Z_0 vectors.
- 12:53 entry 17 (PROVED; addendum to K2-RESID, theta*_X <= 0.1459, so 1 - 3 theta* >= 0.5623 and theta* < 1/6).
  (d) p_1 = 4 is impossible: |N_0| = 2 by K2-RESID (c); if no d = 1 event lies in N_0, H > 4/4; if exactly one does, three
      heavy events off x0 carry > 3/4 while COLB at x0 (n_{x0} = 4) needs U_{x0} = sum_{N_0} u >= 1 - 3 theta* > 1/2;
      if both N_0-events have d = 1, U_{x0} > 1/2 and the two heavy events off x0 carry > 1/2. Each time sum_{A_0} u > 1.
  (e) p_1 = 3 (so m_4 = 1 and the other five events of A_0 have d = 2) leaves exactly two configurations:
      (P) |N_0| = 1, N_0 = {a0} with d_{a0} = 2 and f_{x0} = r_{a0}/3, and three heavy events off x0 (u > 1/4 each, H > 3/4);
      (Q) |N_0| = 2, both x0-neighbours have d = 1 with u' + u'' >= 1 - 3 theta*, and one heavy event off x0.
      Proof: |N_0| = 2 with j heavy events in N_0: j = 0 gives U_{x0} <= 1 - H < 1/4; j = 1 gives two heavy events off
      x0 (> 1/2) plus U_{x0} > 1/2. |N_0| = 1: d_{a0} >= 2 by (a), so all three heavy events are off x0.
  So for theta*_X <= 0.1459 the whole of k = 2 is reduced to (P) and (Q) (for that X).

## RESUMED SESSION
- 18:09 UTC: resumed after an external pause. Working time used before the pause: 12:03:39 - 12:55 (~52 min).
  Remaining working time ~38 min. NEW DEADLINE (working time): 18:47 UTC.
  Plan: re-read the context needed for configurations (P) and (Q) of entry 17 and try to close them
  (this would exclude k = 2 whenever theta*_X <= 0.1459 for some X); otherwise extend the reductions.
- 18:14 entry 18 (PROVED). K2-X0COL (k = 2, ANY chi, X in {Y,Z}; notation of entries 3, 8, 13).
  For a in N_0 = N_A(x0) cap A_0 put W_a = Re(r_a conj f_{x0}). Then
    (i)  sum_{a in N_0} c_a (3 + W_a) = 1/3     [real part of 3.101(a) at x0; a1, a2 contribute (1/9)*3 each];
    (ii) every a in N_0 with d_a = |N_X(a) cap X_0| = 1 has c_a(3 + W_a) < 1/6.
  Hence the events of N_0 with d_a = 1 cannot carry (i) alone: N_0 has an event with d_a >= 2, or |N_0| >= 3.
  Proof of (ii). Let y be the X_0-neighbour of a, u = u_y in (0, 1/4) (X_0: four events, u-sum 1/4, all u > 0 by
  Cor 3.2). K2-CLASSES (c) with a ~ x0, c_{x0} = 1/12: c_y(3 + r_a conj f_y) = 1/2 + (3 + r_a conj f_{x0})/12. Real
  parts, c_y = (1 - u)/9: c_y Re(r_a conj f_y) = (5 + W_a + 4u)/12, and |c_y r_a conj f_y| = |r_a| s_y |phi_y| <=
  |r_a| sqrt(c_y u) (3.101(a)). If W_a <= -2 then 3 + W_a <= 1 and c_a(3 + W_a) <= c_a < 1/9. If W_a > -2, then
  5 + W_a + 4u > 0 and rho_a = |r_a|^2 >= k(u) := (5 + W_a + 4u)^2/(16u(1 - u)); d/du log k = 8/(5 + W_a + 4u) -
  (1 - 2u)/(u(1 - u)) < 8/3 - 8/3 = 0 on (0, 1/4] ((1 - 2u)/(u(1-u)) is decreasing, = 8/3 at u = 1/4), so
  rho_a > k(1/4) = (6 + W_a)^2/3 (strict: u < 1/4). With c_a = 1/(9 + rho_a) and V = 6 + W_a > 4:
  c_a(3 + W_a) < 3(V - 3)/(27 + V^2) <= 1/6 (the maximum over V is at V^2 - 6V - 27 = 0, V = 9, value 18/108).
  COROLLARY (kills configuration (Q) of entry 17, and more). If theta*_X < 1/3 (e.g. chi_X <= 1/2) then |N_0| <= 2
  (K2-SUB+ (iii)), so N_0 contains an event with d_a >= 2. In particular (Q) [|N_0| = 2, both of X_0-degree 1] is
  impossible, and for theta*_X <= 0.1459 the whole of k = 2 is reduced to configuration (P) of entry 17.
- 18:17 entry 19 (PROVED). K2-P: configuration (P) of entry 17 (k = 2, theta*_X <= 0.1459, N_0 = {a0}, d_{a0} = 2,
  three heavy events h off x0 with d_h = 1, u_h > 1/4, the other five events of A_0 of X_0-degree 2 and light
  (Lambda := their u-sum = 1 - H < 1/4, Lambda > 0), exactly one y* in X_0 with n_{y*} = 4, the other three n_y = 3).
  (a) Heavy events at a common X_0-neighbour are twins: for heavy h at y, K2-CLASSES (c) (h !~ x0) gives
      r_h conj f_y = 1/(2c_y) - 3 = K(u_y) := 3(1 + 2u_y)/(2(1 - u_y)) > 0, so f_y != 0 and r_h = K f_y/|f_y|^2;
      two heavy events at y have equal r, hence equal u, c and y-vector; and c_h(3 + K) = (1 - u_h)/(2(1 - u_y))
      (3 + K = 9/(2(1 - u_y))).
  (b) y* has >= 2 heavy neighbours: COLB at y* (n = 4, u* := u_{y*} < 1/4) gives U_{y*} >= 1 - 9 theta* u*/(1-u*)
      >= 1 - 3 theta* > 0.56, while one heavy neighbour gives U_{y*} < max_h u_h + Lambda < (1/2 - Lambda) + Lambda.
  (c) (P1) all three heavy events at y* is IMPOSSIBLE: by (a) they have a common u = v with 3v = H < 1, so the real
      column identity at y* (3.101(a)) reads 3(1-v)/(2(1-u*)) + c_b(3 + W_b) = 1 with b the fourth (light) neighbour;
      3(1-v)/(2(1-u*)) > 1/(1-u*) > 1 forces W_b = Re(conj(r_b) f_{y*}) < -3, so |r_b|^2 > 9/|f_{y*}|^2 > 3 (|f|^2 <=
      9u*/(1-u*) < 3), i.e. u_b > 1/4 > Lambda >= u_b: contradiction.
  (d) (P2) exactly two heavy events h, h' at y* (twins, u = v in (1/4, 3/8)), the third heavy h'' at y'' with
      n_{y''} = 3. Then: (i) u* > 0.1599 [U_{y*} <= 2v + Lambda < 3/4, so 9 theta* u*/(1-u*) > 1/4], hence the other
      three X_0 events have u-sum < 0.0901; (ii) nu_X >= 1/4 + (1-v)(2+u*)/(12 v (1-u*)) > 0.607: (T2) for the twins
      (y_h = y_h') gives sum_{x in N(h) cap N(h')} |M_hx|^2 = 3c_h/4 + (nu - 1/4)v, and the term x = y* alone is
      c_h c_{y*}(3 + K)^2 = 9c_h/(4(1-u*)); so (nu - 1/4)v >= c_h 3(2 + u*)/(4(1 - u*)); (iii) hence nu_{X^c} <
      0.393 (nu_Y + nu_Z <= 1, 3.101(g)). (P2) is NOT closed.
  So for theta*_X <= 0.1459 the whole of k = 2 is reduced to (P2) (for that X), which needs nu_X > 0.607.
- 18:22 entry 20 (PROVED; checks). Three results.
  (A) COL-CS (any H8, X in {Y,Z}, x in X, any k): with R_x = sum_{a in N_A(x)} s_a lam_a and rho_x = 9u_x/(1-u_x):
      R_x conj(f_x) = (3 - n_x + U_x)/3 (real), hence (3 - n_x + U_x)^2 <= rho_x (n_x - U_x) U_x; for n_x = 3:
      U_x <= 27 u_x/(1 + 8 u_x).  Proof: 3.101(a) sum_{N_A(x)} c_a(3 + r_a conj f_x) = 1 with sum_{N_A(x)} c_a =
      (n_x - U_x)/9 (c_a = (1-u_a)/9); Cauchy-Schwarz |R_x|^2 <= (sum c_a)(sum |lam_a|^2) = (n_x - U_x)U_x/9
      (|lam_a|^2 = u_a), and |f_x|^2 <= rho_x (3.101(a)).  CHECK check_cs.py seed 5 (40 genuine eight-plane pairs,
      604 events): identity to 5.0e-15, inequality max excess 1.4e-12 (equality cases), n = 3 bound slack >= 2.08.
  (B) K2-P2: configuration (P2) of entry 19 is IMPOSSIBLE (so (P) is impossible).  Let U' = u_{h''}, u* = u_{y*}.
      (alpha) h'' is not adjacent to y*, so U_{y*} <= 1 - U'; COLB at y* (n = 4): U' <= 1 - U_{y*} <= 9 theta* u*/(1-u*).
      (beta) entry 19(a) at y'': |r_{h''}||f_{y''}| = K(u_{y''}) and |f_{y''}|^2 <= rho_{y''} give rho_{h''} >= g(u_{y''}),
      g(u) = (1+2u)^2/(4u(1-u)), decreasing on (0,1/4] (g'/g = 4/(1+2u) - (1-2u)/(u(1-u)) <= 0 iff u <= 1/4);
      u_{y''} < 1/4 - u* (X_0 has four events, u-sum 1/4, all u > 0). So u_{y''} >= u_low(rho(U')), where rho(U) =
      9U/(1-U) and u_low(rho) = [(rho - 1) - sqrt(rho^2 - 3 rho)]/(2(1 + rho)) is the root of g = rho in (0,1/4].
      (gamma) U' in (1/4, 1/2): heavy, and the two twins carry > 1/2.
      Hence U' < Psi(U') := 9 theta* phi(1/4 - u_low(rho(U'))), phi(u) = u/(1-u); Psi is increasing in U' and in theta*.
      For theta* = 0.1459, cert_p2.py (exact rationals, 64 subintervals [U_k, U_{k+1}] of [1/4, 1/2], rigorous lower
      bounds for u_low by bisection on the decreasing g) verifies Psi(U_{k+1}) <= U_k on every subinterval (min gap
      0.0637; Psi(1/2) < 0.3649). By hand: U' < Psi(1/2) < 0.3649, then U' < Psi(0.3649) < 0.296, then
      U' < Psi(0.296) < 0.213 < 1/4: contradiction (values 0.36482, 0.29516, 0.21208 recomputed in floating point).
  (C) THEOREM K2-CLOSE. H8 with exactly two rigid events in A (k = 2) and theta*_X <= 0.1459 for X = Y or X = Z
      (in particular if chi_X <= 0.29 for X = Y or Z) is impossible.
      Proof: entries 12-17 reduce k = 2 with theta*_X <= 0.1459 to (P) and (Q) (re-checked 18:20: K2-SUB, K2-SUB+,
      entry 14, K2-RESID (b)-(c), entry 17 (d)-(e)); (Q) is excluded by K2-X0COL (entry 18), (P1) by entry 19(c),
      (P2) by (B).  [chi_X <= 0.29 => theta_X = chi(t/2 + chi)/(1 + 2 t chi) (t = sqrt(nu)) is increasing in t, so
      theta_X <= 0.29 * 0.79/1.58 = 0.145.]  Note also: K2-X0COL makes entry 13 (i) and K2-RESID (a) one-liners.

## FINAL REPORT, version 2 (written 18:25 UTC after the resumed session; supersedes the outcome/table of version 1)

### Outcome
H8 is NOT excluded, but the case k = 2 is now closed whenever one of the two 11-event contexts has small theta*:
* THEOREM K2-CLOSE (entry 20 (C)): H8 with exactly two rigid events in A and theta*_X <= 0.1459 for X = Y or X = Z
  (in particular chi_X <= 0.29 for X = Y or Z) is impossible.
New in the resumed session (all PROVED): K2-X0COL (entry 18; any chi: an x0-neighbour of X_0-degree 1 contributes
< 1/6 to the x0 column sum 1/3), K2-P (entry 19: heavy events at a common X_0-neighbour are twins; (P1) excluded;
(P2) needs nu_X > 0.607), COL-CS (entry 20 (A); any H8: R_x conj f_x = (3 - n_x + U_x)/3 and (3 - n + U)^2 <=
rho_x (n - U) U), K2-P2 (entry 20 (B); computer-assisted certificate cert_p2.py in exact rationals, plus a 3-step
hand iteration). Earlier results of version 1 (entries 1-17) stand; entry 13 (i) and K2-RESID (a) now follow in one
line from K2-X0COL.

### Remaining sub-cases (exactly)
| sub-case | status |
|---|---|
| k = 2, theta*_X <= 0.1459 for X = Y or Z (e.g. chi_X <= 0.29) | EXCLUDED (K2-CLOSE) |
| k = 2, theta*_X < 158/399 for some X, at most one event of A_0 with u_a > 25/133 | EXCLUDED (K2-SUB) |
| k = 2, 0.1459 < theta*_X < 1/3 for the better X, >= 2 events of A_0 with u_a > 25/133 | OPEN; known: d_a >= 1, 2 <= p_1 <= 4, n_x in {3,4} on X_0, |N_0| <= 2 and N_0 contains an event of X_0-degree >= 2 (K2-X0COL), m_4 <= 2 and H <= p_1 - 2 + 3 theta* (theta* <= 1/4), p_1 = 2 needs theta* > 0.146 |
| k = 2, theta*_Y, theta*_Z >= 1/3 | OPEN; K2-CLASSES, K2-DEG, K2-DREQ, K2-X0COL, COL-CS, H8-DEG2, YZ-CALC apply |
| k = 1 | OPEN (H8-PHI0, H8-DEG2, COLB, COL-CS, YZ-CALC, TAIL-COVER) |
| k = 0 | OPEN (same) |
| d = 20, 21, 22 | no d-specific argument; all statements are uniform in d |

### Checks (added)
* check_x0col.py: scalar steps of K2-X0COL (2e5 samples; max c(3+W) = 0.16650 < 1/6; max of 3(V-3)/(27+V^2) is 1/6 at V = 9;
  no monotonicity violation of k(u)).
* check_cs.py seed 5 (40 genuine eight-plane pairs, 604 events): COL-CS identity 5.0e-15, inequality (equality cases
  1.4e-12), (T2R) 2.1e-15, (DEG2) 1.6e-14. Log: check_cs.log.
* cert_p2.py: exact rational certificate for K2-P2 at theta* = 0.1459 (min gap 0.0637).
* Not testable on realizations: everything that uses k = 2 together with |Y| = |Z| = 11 (no such realization exists);
  these statements are derived from identities that are checked (3.101(a), (T2), (T2R), COLB ingredients, COL-CS).

### Next ideas (updated)
1. Extend K2-CLOSE to 0.1459 < theta* < 1/3: the residual configurations are p_1 in {2,3,4} with heavy single-neighbour
   events; the twin lemma (entry 19 (a)), K2-X0COL, COL-CS at the n = 3 events and the COLB/g-iteration of K2-P2 are the
   tools; the bottleneck is p_1 = 2 with one d = 1 event in N_0 and one heavy off x0 (needs theta* > 0.146).
2. Large theta* in k = 2: replace COLB by COL-CS (no chi needed) at the X_0 events: (3 - n + U)^2 <= rho (n - U) U.
3. k <= 1: K2-X0COL and K2-P2 used the integrality of X_0 (masses between 1/12 and 1/9); for k = 1 the analogous class
   structure is N_X(a1) (four events, mass 1/3, u-sum 1) and its complement (seven events, mass 2/3, u-sum 1).
- 18:24 entry 21 (PROVED; extension of K2-CLOSE to theta*_X < 1/6 up to one configuration).
  THEOREM K2-CLOSE+. Let H8 have k = 2 and theta*_X < 1/6 for X = Y or X = Z. Then (for that X) A_0 has exactly two
  events of X_0-degree 1, namely a' in N_0 (u_{a'} in (25/133, 1/4)) and a heavy h off x0 (u_h > 1/4); N_0 = {a', a0}
  with d_{a0} = 2; u_{a'} + u_h <= 3 theta*_X; u_{a'} + u_{a0} >= 1 - 3 theta*_X; exactly two X_0-events have n_x = 4;
  the six events of A_0 other than a', h have X_0-degree 2.  In particular theta*_X > 0.14599 (configuration (R)).
  Proof (theta* < 1/6 < 1/4 < 1/3, so K2-SUB+, entry 14 apply): p_1 in {2,3,4}.
  p_1 = 4: by K2-X0COL at most one d = 1 event lies in N_0 (|N_0| <= 2 contains an event of degree >= 2), so >= 3 heavy
  events off x0 (> 3/4); if |N_0| = 2, COLB at x0 gives U_{x0} >= 1 - 3 theta* > 1/2 on N_0, disjoint from them: sum > 1;
  if |N_0| = 1 all four are off x0: sum > 1.
  p_1 = 3: |N_0| = 2 gives (as above) >= 2 heavy events off x0 plus U_{x0} > 1/2: sum > 1. |N_0| = 1: N_0 = {a0} with
  d_{a0} >= 2 (K2-X0COL), three heavy events off x0, H > 3/4 > 3 theta*, so m_4 = 1 (entry 14: H(m_4 - 1) <= 3 theta*,
  m_4 >= 4 - p_1) and the other five events have degree 2: configuration (P). Entry 19 (b) needs only 1 - 3 theta* > 1/2
  (theta* < 1/6); (P1) is excluded as before (no theta* used); (P2) by K2-P2, whose certificate holds for theta* = 1/6
  (cert_p2b.py 1/6 256: OK, min gap 0.0265; Psi is increasing in theta*, so all theta* <= 1/6 are covered; it fails at
  theta* = 3/16).
  p_1 = 2: entry 14 gives m_4 = 2, the six other events of degree 2, H <= 3 theta* < 1/2. Both d = 1 events off x0 would
  give H > 1/2; both in N_0 is excluded by K2-X0COL; so one (a') in N_0, one (h) off x0, H > 1/4 + 25/133 = 0.43797 so
  theta* > 0.14599; N_0 = {a', a0} with d_{a0} = 2 and COLB at x0 gives u_{a'} + u_{a0} >= 1 - 3 theta*.
- 18:27 entry 22 (PROVED). Configuration (R) of entry 21 is IMPOSSIBLE; hence
  THEOREM K2-CLOSE+ : H8 with k = 2 and theta*_X < 1/6 for X = Y or X = Z is impossible; in particular k = 2 is
  impossible whenever chi_Y < 1/3 or chi_Z < 1/3 (theta_X is increasing in t = sqrt(nu) for chi < 1/2, since
  d/dt ∝ chi(1/2 - 2chi^2) > 0, so theta_X <= theta_X|_{t=1} = chi_X/2 < 1/6).
  Proof of (R) impossible. In (R), u_{a'} < 1/4 (u_{a'} + u_h <= 3 theta* < 1/2, u_h > 1/4), so rho_{a'} < 3. By the proof
  of K2-X0COL (ii), W' := Re(r_{a'} conj f_{x0}) > -2 would give rho_{a'} > (6 + W')^2/3 > 16/3: so W' <= -2, hence
  |r_{a'}||f_{x0}| >= 2 and |f_{x0}|^2 >= 4/rho_{a'} > 4/3. COLB at x0 in its first form (c(n - 3 - U) + (1 - U)|phi|^2
  = chi conj(phi) b <= theta* u, with c = 1/12, u = 1/4, n = 4, 12|phi_{x0}|^2 = |f_{x0}|^2):
  (1 - U_{x0})(1 + |f_{x0}|^2) <= 3 theta* < 1/2, so 1 - U_{x0} < 3/14, U_{x0} = u_{a'} + u_{a0} > 11/14. With u_h > 1/4
  (h not in N_0): sum_{A_0} u > 11/14 + 1/4 > 1, contradiction.
- 18:25 (clock: entry 22 was written at 18:24, not 18:27.) Hand chain for K2-P2 at theta* = 1/6 (Psi increasing in
  theta*, so it covers all theta* <= 1/6): U' < Psi(1/2) = 0.41675 -> < 0.37661 -> < 0.34769 -> < 0.32001 -> < 0.28485 ->
  < 0.21666 < 1/4 (each step evaluated at the previous bound rounded up by 0.05%); exact-rational certificate
  cert_p2b.py 1/6 256 (min gap 0.0265).

## FINAL REPORT, version 3 (18:25 UTC; supersedes versions 1-2 where they differ)
MAIN RESULT: THEOREM K2-CLOSE+ (entries 18-22; COMPUTER-ASSISTED only through the explicit monotone chain/certificate of
K2-P2): H8 with exactly two rigid events in A (k = 2) is impossible as soon as theta*_X < 1/6 for X = Y or X = Z, in
particular as soon as chi_Y < 1/3 or chi_Z < 1/3.
| sub-case | status |
|---|---|
| k = 2, theta*_X < 1/6 for X = Y or Z (e.g. chi_X < 1/3) | EXCLUDED (K2-CLOSE+) |
| k = 2, theta*_X < 158/399 for some X, at most one event of A_0 with u_a > 25/133 | EXCLUDED (K2-SUB) |
| k = 2, 1/6 <= theta*_X < 1/3 for the better X, >= 2 events of A_0 with u_a > 25/133 | OPEN (d_a >= 1, 2 <= p_1 <= 4, n on X_0 in {3,4}, |N_0| <= 2 with a degree->=2 event, m_4 <= 2 if theta* <= 1/4) |
| k = 2, theta*_Y, theta*_Z >= 1/3 (both chi > 1/2 roughly) | OPEN (K2-CLASSES, K2-DEG, K2-DREQ, K2-X0COL, COL-CS) |
| k = 1, k = 0 | OPEN (H8-PHI0, H8-DEG2, COLB, COL-CS, YZ-CALC, TAIL-COVER) |
Files: NOTES.md, check_yz.py/.log, check_colb.py/.log, check_x0col.py, check_cs.py/.log, cert_p2.py, cert_p2b.py.
