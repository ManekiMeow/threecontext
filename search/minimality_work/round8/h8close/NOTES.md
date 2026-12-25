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
- 12:45 entry 3 (PROVED). K2-CLASSES: structure of H8 with two rigid events a1, a2 (k = 2), A_0 = A - {a1,a2}.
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
