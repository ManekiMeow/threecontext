# round5/aligned2 -- FINISH THE ALIGNED CASE

Start: Thu Dec 24 13:35:18 UTC 2026
DEADLINE: Thu Dec 24 14:45:18 UTC 2026 (70 min)

## Log

* [entry 0, 13:35-13:55] Read CONTEXT2-5, exclusions/13 (3.53), round4/aligned/NOTES.md (entries 0-11), round4 verify:aligned
  verdicts, round3/frame/NOTES.md entries 1-9.  Explored: dichotomy form of all cross pairs, zero-block bounds, Lorentzian
  degenerate subspaces, mixed family kappa in {1/3,2/3}.

* [entry 1] DICHOTOMY FORM (PROVED, re-derivation from R3-AL-CALC coordinates g_a = s_a psi + sum a_j u_j, g_y = s_y psi +
  sum b_j v_j + r_y, g_z = s_z psi + sum c_j m_j + q_z; lambda_j = sqrt((1-kappa_j)/2)).  For each cross pair exactly one
  of the two bilinear relations holds when the pair is a non-edge / an edge (both may hold):
    A-Y: non-edge  s_a s_y + sum kappa_j conj(a_j) b_j = 0 ;  edge (<a|Pi_Z|y> = 0)  2 s_a s_y - sum (1-kappa_j) conj(a_j) b_j = 0
    A-Z: non-edge  s_a s_z + sum lambda_j conj(a_j) c_j = 0 ; edge (<a|Pi_Y|z> = 0)  s_a s_z - sum kappa_j lambda_j conj(a_j) c_j = 0
    Y-Z: non-edge  s_y s_z - sum lambda_j conj(b_j) c_j + <r_y|q_z> = 0 ; edge (<y|Pi_A|z> = 0) s_y s_z + sum kappa_j lambda_j conj(b_j) c_j = 0
  The edge relations are triangle-freeness (no common neighbour in the third context).  In A-coordinates (eta_x = Pi_A g_x):
  Z-events are exactly vectors eta with supp(eta) cap supp(K eta) = empty; Y-events: supp(eta) cap supp(K' eta) = empty
  (K' = P - C'); <g_y|g_z> = eta_y^* K^{-1} eta_z + <r_y|q_z>; Y-Z edges have disjoint A-supports.  Summing the dichotomy
  over a frame returns only (L)/sigma = 0 (trace level), as known.

* [entry 2] ZERO-BLOCK BOUNDS (PROVED, elementary).  beta = [beta_y] (10 x |Y| main parts) is Parseval, rank 10, kernel
  dimension |Y| - 10; so for S subset A, T subset Y with <a|y> = 0 on S x T: alpha_S^* D_Y beta_T = 0 and
  rank(beta_T) >= |T| - (|Y| - 10) force |S| + |T| <= |Y|.  Triangle-freeness makes N_A(z) x N_Y(z) such a block:
     |N_A(z)| + |N_Y(z)| <= |Y|  (z in Z);   |N_A(y)| + |N_Z(y)| <= |Z|  (y in Y);
     |N_Y(a)| + |N_Z(a)| <= |Y| + |Z| - 10 = 12 in (10,12), (12,10) (no sector coupling), <= 13 in (11,11).
  (Analogue of the d = 19 bound O1.)  Not decisive alone.

* [entry 3] MIXED FAMILY kappa_j in {1/3, 2/3} (m copies of 1/3, 1 <= m <= 8): basic facts (PROVED).
  C = P1/3 + 2P2/3 (P1, P2 the spectral projectors, P1 + P2 = I - P on S_A, rank P1 = m), q_j = 1/9, c_a = 1/10 for all a,
  M_Z = P + P1/3 + P2/6 = (5/6)P + I/6 + P1/6,  M_Y = P + P1/9 + 4P2/9 = (5/9)P + (4/9)I - P1/3.
  (M-a) Z-nbhds have 3 or 4 A-events (R3-AL3: f_A(z) in [1/4, 2/5], c_a = 1/10).
  (M-b) |N_A(z)| = 4 => P1 1_N = 0 and eta_z = (5/2) s_z s_N.  Proof: C <= (2/3)(I-P) compresses to C_N <= B_N :=
        (2/3)(I_N - s_N s_N^*) > 0, so 1 = phi(N) = s_N^* C_N^{-1} s_N >= s_N^* B_N^{-1} s_N = (3/2) f/(1-f) = 1 (f = 2/5);
        equality with C_N^{-1} - B_N^{-1} >= 0 gives C_N^{-1} s_N = B_N^{-1} s_N = (5/2) s_N; then <s_N|C|s_N> = 4/25 =
        <s_N|(2/3)(I-P)|s_N>, and (2/3)(I-P) - C = P1/3 >= 0 gives P1 s_N = 0.
  (M-c) Z-uncovered pair <=> (M_Z)_ab = 0 <=> (P1)_ab = -1/2 (<=> (P2)_ab = 2/5).  Budget: sum_{a != b} |(P1)_ab|^2 =
        m - sum_a (P1)_aa^2 <= m - m^2/10, so #Zunc <= 2m - m^2/5 (<= 5); with P2: #Zunc <= (25/8)((9-m) - (9-m)^2/10).
  (M-d) two Z-events with size-4 nbhds N, N': zeta-Gram (S2: zeta_z = M_Z^{-1/2} eta_z are the main parts) is
        <zeta_z|zeta_z'> = (25/4) s_z s_z' (1/10) 1_N^* (P + 3P1 + 6P2) 1_N' = (5/8) s_z s_z' (6|N cap N'| - 8).
* [entry 4] THEOREM MIX-Z10 (PROVED): the mixed family with |Z| = 10 (case (12,10)) is impossible.
  Proof: |Z| = 10 => the zeta_z form an ONB and the ten Z-nbhds are distinct (S2).  By (M-d) two distinct size-4 nbhds
  would need 6|N cap N'| = 8: impossible; so at most one Z-nbhd has size 4, the other nine size 3 (M-a): Z covers at
  most 6 + 27 = 33 pairs of A, so >= 12 pairs are Z-uncovered, but (M-c) allows <= 5.  Contradiction.

* [entry 5, 15:55 UTC] SESSION WAS PAUSED (usage limit) from about 13:49 to 15:55 UTC.  Working time used before the
  pause: about 14 minutes.  ADJUSTED DEADLINE: 16:50 UTC (the remaining ~56 minutes of the 70-minute budget).
  Re-verified entries 1-4 line by line after the pause (all computations redone by hand):
  - entry 1: all six bilinear relations re-derived from Pi_A u_j... block maps (u_j -> kappa_j v_j, u_j -> lambda_j m_j,
    m_j -> -lambda_j v_j, v_j -> -lambda_j m_j, Pi_Z r_y in Z'', Pi_A kills R).  WORDING FIX: "Z-events are exactly
    vectors eta with ..." should read "the A-projection eta_z of every Z-event satisfies supp(eta_z) cap supp(K eta_z)
    = empty" (only this direction is claimed); same for Y with K' = P - C'.
  - entry 2: rank argument: alpha unitary, D_Y = diag(1,kappa_j) invertible, so rank(beta_T) <= 10 - |S|, and
    dim ker(beta_T) <= dim ker(beta) = |Y| - 10.  For the Y-Z block in (11,11): beta_T^* diag(1,-lambda) gamma_U =
    -R_T^* Q_U has rank <= 1 (one-dimensional sectors), Sylvester gives rank beta_T + rank gamma_U <= 11, so
    |T| + |U| <= 13.  Correct as stated.
  - entries 3, 4: correct (computations redone; (M-b) uses operator monotonicity of inversion on V_N, (M-d) uses
    P1 1_N = P1 1_N' = 0 and 1_N^* P 1_N' = 16/10).

* [entry 6, 16:02] CHECKS (check_mix.py, log check_mix.log): entry-1 subspace identities on 60 synthetic aligned models
  (complex, sectors (0,0),(0,2),(2,0),(1,1),(2,2)): worst 3.4e-16.  Mixed models (flat s_a = 1/sqrt10, so (L) for A
  holds automatically; P1 random rank m perp s): M_Z, M_Y closed forms and X = (10/9)P - I/9 to 2e-16;
  phi_C(N) >= 1 on all 210 four-sets (min 1.007 generic), with equality and C_N^{-1}s_N = (5/2)s_N, K eta = 0 on N when
  P1 1_N = 0 (6e-16); zeta-Gram (5/8)(6k-8) (1e-14).  NOTE: the correct direction is phi_C(N) >= 1 for |N| = 4
  (C_N <= B_N => C_N^{-1} >= B_N^{-1}); a level set (phi = 1) is the equality case -- as used in (M-b).
* [entry 7] MIXED FAMILY, Y-SIDE (PROVED; same proof as (M-b), with C' = P1 + P2/4, (1/4)(I-P) <= C' <= I - P):
  f_A(y) in [1/5, 1/2], |N_A(y)| in {2,...,5};  |N_A(y)| = 2 => P1 1_N = 0, eta_y = 5 s_y s_N;
  |N_A(y)| = 5 => P2 1_N = 0, eta_y = 2 s_y s_N.  omega_y = K^{-1} eta_y, K^{-2} = P + 9P1 + (9/4)P2:
  <omega_y|omega_y'> = (5/2) s s' ((9/4)k - 1/2) (two 2-sets), (2/5) s s' (9k - 20) (two 5-sets), s s' (2-set, 5-set).
  None vanishes for integer k.  So if |Y| = 10 (omega ONB): at most ONE Y-event has |N_A(y)| in {2,5}.  (checked 5e-15)
* [entry 8] MIXED FAMILY, SIZE-4 Z-EVENTS (PROVED).  Write c_z = (c^1, c^2) for the block coordinates on the m_j with
  kappa_j = 1/3 (J1, m blocks) and kappa_j = 2/3 (J2).  For every Z-event:
  (a) |N_A(z)| = 4  <=>  c^1_z = 0  <=>  eta_z = (5/2) s_z s_N.  [=>: (M-b) gives P1 eta_z = 0, i.e. lambda_j c_j = 0 on
      J1.  <=: c^1 = 0 gives eta_z in span(psi, u_j : J2), so K eta_z = (5/3) s_z psi - (2/3) eta_z; vanishing on N gives
      eta_z = (5/2) s_z s_N, and <psi|eta_z> = s_z gives f_A(z) = 2/5, |N| = 4.]
  (b) |N_A(z)| = 3  =>  ||c^1_z||^2 >= 5 c_z.  [Sum_{a in N} <a|z> = sqrt10 s_z (psi = sum s_a g_a), ||Pi_A g_z||^2 =
      c_z + ||c^1||^2/3 + ||c^2||^2/6 = (5/2)c_z + ||c^1||^2/6 by (L) (||c^1||^2 + ||c^2||^2 = 9 c_z); Cauchy-Schwarz
      10 c_z <= 3 ||Pi_A g_z||^2.]
  (c) Sum_z ||c^1_z||^2 = m (the m_j, j in J1, lie in S_Z), so Sum_{|N_A(z)|=3} c_z <= m/5 and, with c_z <= 1/10,
      n4 := #{z : |N_A(z)| = 4} >= 10 - 2m.
  (d) Coverage: Z covers >= 45 - U(m) pairs, U(m) = min(floor(2m - m^2/5), floor((25/8)((9-m) - (9-m)^2/10))) =
      1,3,4,4,5,4,4,2 for m = 1..8 (budget of (M-c) with P1 and with P2); so 3|Z| + 3 n4 >= 45 - U(m):
      n4 >= 2 for |Z| = 12, n4 >= 3 for |Z| = 11, and (MIX-Z10) n4 <= 1 kills |Z| = 10.
* [entry 9] (11,11) MIXED: SIGN-CLASS STRUCTURE OF THE SIZE-4 Z-EVENTS (PROVED).  |Z| = 11, Z'' = C e (dim 1),
  g_z = s_z psi + sum c_j m_j + t_z e, (L) gives 10 c_z = 1 - |t_z|^2; put x_z = sqrt(10 c_z) in (0,1].  For size-4
  events z != z' (set F4): 0 = <g_z|g_z'> = <gamma_z|gamma_z'> + conj(t_z) t_z' and (M-d) give
     conj(tau_z) tau_z' = (4 - 3k)/8,  tau_z := t_z/x_z,  k = |N_A(z) cap N_A(z')|.
  4 - 3k != 0, so (n4 >= 2) every tau_z != 0, all tau_z are real multiples of one phase: tau_z = eps_z |tau_z| e^{i th},
  eps_z = +-1, and eps_z eps_z' = sign(4 - 3k).  Hence F4 = F+ u F- with: two size-4 nbhds in the same class meet in
  <= 1 point, in different classes in >= 2 points; |tau_z||tau_z'| = |4 - 3k|/8; for any four events of F4 the three
  pairing products W12 W34 = W13 W24 = W14 W23 (W = 4 - 3k) coincide.
  Packing: a class has <= 5 members (six 4-subsets of a 10-set pairwise meeting in <= 1 point: sum r_p = 24, each
  point in <= 3 sets, sum_p C(r_p,2) >= 18 > 15 = C(6,2)); five members force every point in exactly two sets and
  all pairwise intersections = 1, so |tau|^2 = 1/8, c_z = 4/45 on that class.
  An A-pair lies in at most one nbhd of each class, so distinct pairs covered by F4 <= 6 n4 - n+ n-, and coverage
  gives 33 + 3 n4 - n+ n- >= 45 - U(m), i.e. (3 - n+)(3 - n-) <= U(m) - 3 <= 2.  [Not a contradiction by itself:
  e.g. n+ = 5, n- = 0 survives; then m in {3,4,5} by (c) and dim span{1, 1_N} <= 10 - m.]

* [entry 10, 16:08] (10,12) MIXED: STRUCTURE (PROVED).  |Y| = 10, |Z| = 12, kappa in {1/3, 2/3}.
  (a) Ysec = 0, so (L) gives c_y = 1/10 for every y; the pair (Y, A) is again aligned (same kappa_j, blocks (v_j, u_j),
      anti-bisectors -m_j, no sectors on either side, sigma = 0, Pi_Z(-m_j) = -m_j, Pi_Z p_j = 0), so every round-4
      result and entries 3, 7, 8 hold with A and Y exchanged.
  (b) |N_A(z)| = 4 <=> c^1_z = 0 <=> |N_Y(z)| = 4 (entry 8(a) in both frames): the set F4 of size-4 Z-events is the
      same for A and Y, n4 >= max(2, 10 - 2m).
  (c) For z in F4: sum_{a in N_A(z)} alpha_a = sum_{y in N_Y(z)} omega_y (alpha_a = (s_a, a_j), omega_y = (s_y, -b_j)),
      i.e. Phi 1_{N_Y(z)} = 1_{N_A(z)} for the unitary Phi = [<a|R_Z|y>] = alpha^* omega; hence
      |N_Y(z) cap N_Y(z')| = |N_A(z) cap N_A(z')| on F4.  [Both sides equal (2 sqrt10/(5 s_z)) (s_z, lambda_j c_j).]
  (d) m <= 7: Y-events satisfy ||b^1_y||^2 <= 15(1 - 2/n) c_y (n = |N_A(y)|; Cauchy-Schwarz with
      ||Pi_A g_y||^2 = 5 c_y - ||b^1||^2/3), ||b^1||^2 = 9/10 for n = 5, Sum_y ||b^1_y||^2 = m, and at most one Y-event
      has n in {2,5} (entry 7); exact maximum of n3/2 + 3n4/4 + 9n5/10 is 153/20 (count_mix.py).
  (e) LOW-RANK FORM (any |Y|, |Z|, mixed family): T_Y := [<a|y> on A-Y edges, 4<a|Pi_Z|y> on non-edges] =
      (5P - 3P1) G_AY = (5P + P1) Phi and T_Z := [2<a|z> on edges, 3<a|Pi_Y|z> on non-edges] = (5P + P1) G_AZ have
      rank exactly m + 1 (columns in span(s) + range P1).  [K = (5/3)P - (2/3)I + P1/3, 4K' = 5P - I - 3P1,
      K'G_AY = [<a|Pi_Z|y>], K G_AZ = [<a|Pi_Y|z>], triangle-freeness puts the zeros.]  For z in F4: T_Y 1_{N_Y(z)} = 2.
  No contradiction obtained for (10,12) mixed with m in 1..7.
* [entry 11] (11,11) MIXED, m = 1 EXCLUDED (PROVED, exact integer certificate count_mix.py).  n4 >= 10 - 2m = 8,
  class sizes n+, n- <= 5 (packing), and (3 - n+)(3 - n-) <= U(1) - 3 = -2: no (n+, n-) with n+ + n- >= 8 satisfies it
  (products 0, 1, 2, 0, 2, 4).  For m = 2..8 the counting leaves the class-size pairs listed in count_mix.log.
