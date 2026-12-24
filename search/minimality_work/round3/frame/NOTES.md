# Round 3, direction FRAME (nine-block regime by the frame method; generalize THM-S18)

Target: exclude the nine-block regime for a 10-event context A whose other contexts Y, Z have <= 12 events, at least
one <= 11 (covers the four open partitions), or sharp partial results.

## Log

* [entry 0] Read CONTEXT2.md, CONTEXT3.md, exclusions/13, round2/stability/NOTES.md, THM-S18 / DELTA-STAR / GF proofs
  (round2/workflow_output.json), verify-stability/VERDICTS.md, d20/NOTES.md, RESULTS §1.2-1.3, §3, exclusions 01, 02
  (Lemma 1.4, Thm 1.6), 03 (Cor 3.2, Lemma 3.5, Thm 3.7), 06.  Setting up scripts.

* [entry 1] ALIGNED FAMILY DATA CHECKED (analytic derivation; no numerical instance except the S18 boundary).
  Setting: pair (A,Y) with nine blocks and sigma_AY = 0 (equality case of Thm 3.53(a) with 9 blocks), Z third.
  Then Pi_Z m_j = m_j, Pi_Z p_j = 0 (Thm 3.53(a)), and C psi, the 9 blocks span(u_j,v_j), R = rest reduce all three
  projections; on R: Pi_A = 0, Pi_Y = P_{Ysec}, Pi_Z = P_{Z''}.  On block j (basis p_j, m_j): F = diag(1+k_j, 2-k_j),
  E = (k_j - 1/2)(p p^* - m m^*), hence E u_j = (k_j-1/2) v_j, E v_j = (k_j-1/2) u_j, E m_j = (1/2-k_j) m_j.
  With eps_j = 2k_j - 1 (sum eps_j^2 = 1):  y_a = (3 s_a, eps_j a_j) in basis (e0, v_j), a_j = <u_j|g_a>, so
  frame = diag(9, eps_j^2) [OK]; Z-equation Lambda_N x = diag(3, -eps_j) x with x = (s_z, <v_j|g_z>) [OK = diag(3,1-2k_j)];
  Y-equation Lambda_N x = diag(3, k_j eps_j) x with x = (s_y, <v_j|g_y>) [OK = diag(3, k_j(2k_j-1))].
  Per event: A: sum_j eps_j^2 |a_j|^2 = u_a; Y: 8c_y = sum_j (1-eps_j^2)|<v_j|g_y>|^2; Z: 8c_z = sum_j(1-eps_j^2)|<m_j|g_z>|^2.
  NEW observation: frame = D_Z^2 (diag(9,eps^2) = diag(3,-eps)^2), as in S18 (diag(9,1) = diag(3,1)^2).  This identity
  Q = L_Z^2 FAILS in general (explore3.py: (10,11,29) |Q - L_Z^2| = 0.23, 0.66); it holds in S18 and the aligned family.
  S18 is the boundary eps -> (0,..,0,-1) (k_9 -> 0); there m_9 in S_Z forces t = ||Pi_Z q||^2 >= 1/2.

* [entry 2] BASIC EXACT IDENTITIES (PROVED; check_basic.py, errors <= 1.3e-14 on 10_11_29 (both orders), point-C, point-B).
  A a 10-event context, Y, Z the others, everything in S_A with orthonormal basis (g_a).
  (B1) Q_ab := y_a^* y_b satisfies Q = I + 4(X + X^*), X := Pi_A Pi_Y Pi_Z Pi_A (3-path matrix, zero diagonal).
       Proof: <a|E^2|b> = <a|(Pi_Y+Pi_Z-1/2)^2|b> - (9/4)s_a s_b... = <a|Pi_Y Pi_Z + Pi_Z Pi_Y|b> + delta_ab/4 - (9/4)s_a s_b,
       and y_a^* y_b = 9 s_a s_b + 4<a|E^2|b>.  So Dl_ab = 16|T_ab|^2 - (1 - u_a - u_b), T = X + X^*.
  (B2) (edge formula = triangle-freeness, reformulated) For z in Z: eta_z := Pi_A g_z lies in span{g_a: a in N_A(z)}
       and theta_z := Pi_A Pi_Y g_z is orthogonal to it.  GF's neighbourhood equation is equivalent to (B2):
       L^* x_z = eta_z + 2 theta_z, where y_a = L xi_a (xi_a = coordinates of g_a).
  (B3) theta_z = K_Z eta_z + h_z with K_Z := X M_Z^{-1} (M_Z = Pi_A Pi_Z Pi_A, invertible in the nine-block regime)
       and h_z in H_Z := Pi_A Pi_Y Q_Z, Q_Z = S_Z cap S_A^perp, dim H_Z <= dim Q_Z = |Z| - 10.
       Proof: S_Z = (psi + V') (+) Q_Z with Pi_A: psi + V' -> S_A bijective (all cosines > 0); K_Z = Pi_A Pi_Y (Pi_A|)^{-1};
       sum_z theta_z eta_z^* = Pi_A Pi_Y Pi_Z Pi_A = X and sum_z h_z eta_z^* = Pi_A Pi_Y P_{Q_Z} Pi_A = 0 give K_Z M_Z = X.
       So for |Z| = 10 each Z-neighbourhood N satisfies: the compression of K_Z to span(N) is singular, kernel vector
       eta_z; for |Z| = 11, 12 the leakage h_z lives in a FIXED subspace of dimension <= 1, 2.  Same for Y (K_Y = X^* M_Y^{-1}).
  (B4) pair sum: sum_{a<b in N} Dl_ab = U_N^2/2 - U_N + 36||E psi_N||^2 + 8 sum_{a,b in N}|<Eg_a|Eg_b>|^2,
       U_N = sum_N u_a, psi_N = sum_N s_a g_a.  (Any N subset of A.)
  (B5) Y-mass of a in A (general analogue of S18's m_Y(a) = 1/3 + 4 nu_a tan^2 th_a):
       f_Y(a) = 2/3 - pi^Y_a/(9 c_a) + 4 nu^E_a(Y)/(9 c_a),  pi^Y_a = ||Pi_Y g_a||^2 = (M_Y)_aa,
       nu^E_a(Y) = sum_{y in N_Y(a)} |<g_y|E|g_a>|^2 <= ||Pi_Y E g_a||^2.  Proof: expand Pi_Y g_a and psi in Y with the
       edge formula <y|a> = 3 s_a s_y + 2<g_y|E|g_a>: sum_N s_y <g_y|E|g_a> = s_a(1-3f)/2 and
       ||Pi_Y g_a||^2 = 9 c_a f + 12 s_a Re sum_N s_y<..> + 4 nu = 6c_a - 9c_a f + 4 nu.  (S18: pi^Y_a = 3c_a.)
  Data (explore1.py, explore4.py): in (10,11,29) with Y = C (29), Z = B (11): B leaves the triangle {0,6,8} of A-pairs
  uncovered, covers the other 42 exactly once (8 triangles + 3 four-sets).  Dl on the uncovered pairs is POSITIVE
  (+0.010, +0.016, +0.017), triangle pair sums are -0.08..-0.14, four-set pair sums +0.16..+0.17.  So the S18
  mechanism (uncovered pairs cost Dl < 0, triangles pair sum 0) is absent in the nine-block regime.
  The B-uncovered events 0, 6, 8 have C-degree 10, 10, 9 (C covers each of the three pairs 3 times): the uncovered
  pairs are paid for by heavy coverage in the large context C.  (M_B + M_C)_ab/(s_a s_b) in [1.18, 1.74] (rigid: 3/2).

* [entry 3] ALIGNED FAMILY: OPERATOR CALCULUS AND NEIGHBOURHOOD CHARACTERIZATION (PROVED; aligned_check.py).
  Setting: |A| = 10, (A,Y) nine blocks with sigma_AY = 0 (kappa_j in (0,1), sum eps_j^2 = 1, eps = 2kappa-1); Z third,
  |Y|, |Z| arbitrary.  On S_A put C := sum_j kappa_j u_j u_j^* (cosine operator of (A,Y)), K := P - C (Hermitian,
  spectrum {1} u {-kappa_j}).  Then (A-basis matrices, any |Y|, |Z|):
    K_Z = K,  M_Z = (I + K)/2,  M_Y = K^2,  X = (K + K^2)/2,  K_Y = (I + K^{-1})/2,  h_y = h_z = 0.
  Proof: Thm 3.53 equality gives Pi_Z m_j = m_j, Pi_Z p_j = 0, no cap; with p_j, m_j the bisector/anti-bisector of
  (u_j, v_j) one gets Pi_A m_j = lambda_j u_j (lambda_j^2 = (1-kappa_j)/2), Pi_Z v_j = -lambda_j m_j, Pi_A Pi_Y on the
  Y-sector and Pi_A Pi_Z on Z'' vanish (they live in R = (psi + blocks)^perp, killed by Pi_A); read off the diagonal
  matrices in the basis (psi, u_j).  Consequences:
  (AL1) (Z-neighbourhoods) for every z: the compression K_N of K to span N_A(z) is NEGATIVE SEMIDEFINITE with
        one-dimensional kernel C eta_z.  Equivalently  s_N^T C_N^{-1} s_N = 1  (C_N = compression of C, > 0 as
        N != A),  i.e. min{<w|C|w> : w in span N, <psi|w> = 1} = 1, attained exactly at eta_z / s_z.
        Proof: eta_z in span N and K eta_z = theta_z perp span N (B2, h_z = 0); K_N = s_N s_N^* - C_N is
        (negative definite) + (rank one), so its top eigenvalue is the zero eigenvalue, others < 0; Lagrange.
  (AL2) (Y-neighbourhoods) same with C' := sum_j (1-kappa_j)/(2 kappa_j) u_j u_j^* in place of C:
        s_N^T C'_N^{-1} s_N = 1 for N = N_A(y).  (K_Y = P - C'.)
  (AL3) Monotone set function phi_C(N) = s_N^T C_N^{-1} s_N (increasing in N, phi(A) = inf): Z-neighbourhoods are
        exactly level sets phi_C = 1, Y-neighbourhoods phi_{C'} = 1.  Mass bounds:
        f_A(z) in [k_min/(1+k_min), k_max/(1+k_max)],  f_A(y) in [(1-k_max)/(1+k_max), (1-k_min)/(1+k_min)].
  (AL4) (per-event) for every a in A:  <psi_Y^a|g_a> = <psi_Z^a|g_a> = s_a, where psi_Y^a = sum_{y in N_Y(a)} s_y g_y
        (general identity: the two sum to 2 s_a).  Proof: <a|C' M_Y|a> = s_a <psi_Y^a|g_a> by (AL2), and
        C' M_Y = C M_Z = (C - C^2)/2 has diagonal c_a (zero diagonal of X); same for Z.
  (AL5) Y-Z overlaps: <g_y|g_z> = <omega_y|eta_z> + <t_y|r_z>, omega_y := K^{-1} eta_y = Pi_A R_Z g_y
        (R_Z = 2Pi_Z - 1); the omega_y form a Parseval frame of S_A (an ONB if |Y| = 10): R_Z maps psi + span v_j
        isometrically onto S_A (v_j -> -u_j), i.e. the reflection in S_Z swaps the main parts of S_A and S_Y.
        For |Y| = 10:  K g_a = -P_{Omega_a} g_a and K omega_y = -P_{W_y} omega_y  (Omega_a = span{omega_y : y ~ a},
        W_y = span{g_a : a ~ y}): a self-dual pair of ONBs.  Also M_Y = (2 M_Z - I)^2 characterizes the family.
  Checks (aligned_check.py) on the S18 boundary instances point-C (A=0, Y=1, Z=2) and point-B (A=0, Y=2, Z=1)
  (kappa = (1/2)^8 + A-sector q, i.e. kappa_9 = 0): K = P - C, M_Y = K^2, X = (K+K^2)/2 to 2e-15;
  K_N <= 0 with kernel eta_z (top eigenvalue 3e-16); s_N^T C_N^{-1} s_N = 1 on all Z-nbhds (C_N invertible);
  (AL2) and eta_y perp q to 8e-16; (AL4) to 7e-16.  NOTE: in both instances t = <q|Pi_Z|q> = 1, and
  M_Z = (I+K)/2 + (t - 1/2) q q^* (checked 2e-15): the aligned closure contains S18 only with t = 1/2, but K = P - C
  and (AL1) hold in S18 for every t.

* [entry 4] ISOCLINIC ALIGNED CASE EXCLUDED (PROVED).  If (A,Y) is aligned (as in entry 3) and isoclinic
  (all kappa_j = kappa), then kappa = 2/3, all c_a = 1/10, every Y-event has exactly 2 A-neighbours with
  <a|y> = 5 s_a s_y, every Z-event exactly 4 A-neighbours with <a|z> = (5/2) s_a s_z, and |Y| >= 45.
  (kappa = 1/3 is impossible.)  No hypothesis on |Y|, |Z|, d.
  Proof. 9 kappa(1-kappa) = 2 gives kappa in {1/3, 2/3}.  C = kappa(I-P): the minimizer in (AL1) is
  w = P_N psi / f_N, so eta_z = s_z P_N psi / f_N and <a|z> = s_a s_z / f_N, with f_N = kappa/(1+kappa) for every
  Z-nbhd; likewise <a|y> = s_a s_y / f with f = c'/(1+c') = (1-kappa)/(1+kappa), c' = (1-kappa)/(2kappa).
  (AL4) gives f_Y(a) = (1-kappa)/(1+kappa) and f_Z(a) = kappa/(1+kappa).  Then ||Pi_Y g_a||^2 = c_a / f_Y-value
  must equal (K^2)_aa = c_a + kappa^2 (1 - c_a), whence c_a = kappa(1-kappa)/(2 + kappa(1-kappa)) = 1/10.
  kappa = 1/3: f_A(z) = 1/4 = |N_A(z)|/10, impossible.  kappa = 2/3: |N_A(y)| = 10 f = 2 and |N_A(z)| = 4;
  M_Y = K^2 = (5/9)P + (4/9)I has every off-diagonal entry 1/18 > 0, so every one of the 45 pairs of A is the
  neighbourhood of some Y-event: |Y| >= 45.  [This is the frame-method version of Theorem 3.8 (d = 19, isoclinic
  triples), now without the dimension or the size hypotheses.]
