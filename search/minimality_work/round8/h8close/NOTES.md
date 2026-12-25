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
- 12:46 entry 10 (PROVED, elementary; a reformulation for later rounds). K2-RED (k = 2): trine-space reduction to C^6.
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
