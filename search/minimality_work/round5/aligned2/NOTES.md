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
