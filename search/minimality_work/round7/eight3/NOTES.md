# round7 / eight3 : eight planes in (10,11,11)

START: 2026-12-25 06:29:26 UTC
DEADLINE: 2026-12-25 07:39:26 UTC (70 min working time)

## Log
- 06:29 start; read CONTEXT2-7, exclusions/13 (3.52-3.56, 3.59-3.62, 3.68-3.71, 3.73-3.76, 3.86), round6 connect8 NOTES and
  verify-connect8 VERDICTS.
- ~06:50 Setup. Pair (A,X) of H8 (X in {Y,Z}, nu = nu_X, chi = chi_X = 2 sqrt(nu_X') tau_X, omega = nu + chi^2 <= 1).
  Bases: S_A = (psi, u_1..u_8, l), S_X = (psi, w_1..w_8, xh1, xh2). U_A (10x10) columns (s_a, alpha_a, lam_a), U_X (11x11)
  columns (s_x, gamma_x, a_x, b_x). Then G = <g_a|g_x> = U_A^* D U_X, 2K = 2<g_a|Pi_X'|g_x> = U_A^* D' U_X with
  D = diag(1, -I_8/2, [sqrt(nu), 0]), D' = diag(2, I_8/2, [0, chi]) (10x11, last block 1x2), G o K = 0,
  G + 2K = M = 3 s s^T + conj(lam) phi^T (phi = sqrt(nu) a + chi b).
  (The setup entry above was written at 06:35 UTC, not 06:50.)
- 06:38 GUIDANCE (nearmiss.py, real pair probe of round 6 rerun 50 s): the recurring pair-level near-miss (residual 1.289e-4)
  sits at the BOUNDARY nu = 1, chi = 0 (l in S_X). In H8, nu_X -> 1 forces omega_X' <= 4(1-nu_X)nu_X -> 0 (C8-KAPPA), so
  C8-FIFTY for X' gives nu_X < 0.99497: the pair problem is hardest exactly where the OTHER context is cheap.
- 06:50 entry 1 (PROVED; checks below). E8-SIGN: the signed overlap matrix is a near partial isometry.
  Notation: y_a = (3 s_a, lam_a) in C^2 (unit vectors, sum_A y_a y_a^* = diag(9,1)); xt_x = (s_x, phi_x) (sum_X xt xt^* =
  diag(1, omega)); M_ax = y_a^* xt_x = 3 s_a s_x + conj(lam_a) phi_x; eps^x_a = +1 if a ~ x, -1 otherwise; N = eps o M = G - 2K.
  (a) N N^* = I_10 - (1 - omega) conj(lam) lam^T; N^*N = I_X - P_{X_R} + conj(phi') phi'^T, phi'_x = 2<l|g_x> - phi_x
      (= sqrt(nu) a_x - chi b_x); spectra (1^9, omega) and (1^9, omega, 0^{|X|-10}).
  (b) (3P) for a != a': sum_{x in N(a)\N(a')} M_ax conj(M_a'x) = (9 s_a s_a' + conj(lam_a) lam_a')/4 = y_a^* y_a'/4;
      (SA) sum over the symmetric difference = y_a^* y_a'/2; common neighbours: y_a^* diag(1/12, nu - 1/4) y_a' (T2);
      common non-neighbours: y_a^* diag(5/12, chi^2 - 1/4) y_a'.
  (c) (R) Xi_{N(a)} y_a = diag(1/3, nu) y_a  (Xi_N = sum_{x in N} xt_x xt_x^*);  (C) Lam_{N(x)} xt_x = (3 s_x, <l|g_x>).
  Proof: G = U_A^* D U_X, 2K = U_A^* D' U_X (setup entry). (D - D')(D - D')^* = diag(1, I_8, nu + chi^2) gives (a) for N N^*,
  (D-D')^*(D-D') gives N^*N. G(2K)^* = U_A^* D D'^* U_A, D D'^* = diag(2, -I_8/4, 0), and <g_a|P_U|g_a'> = -s_a s_a' -
  conj(lam_a) lam_a' (a != a') give (3P), because G_ax = M_ax [a~x], 2K_a'x = M_a'x [a' !~ x]; (SA) = (3P) + its adjoint
  (G(2K)^* is Hermitian). (R): sum_x xt_x conj(G_ax) = (<psi|g_a>, <2 Pi_X h|g_a>) = (s_a, nu lam_a) as Pi_A 2Pi_X h = nu l
  (Prop 3.75(a), kappa = 0). (C): sum_a y_a G_ax = (3<psi|g_x>, <l|g_x>). [Also: (3P) is Prop 3.72 (P1) plus Hermiticity of
  Pi_A Pi_X Pi_X' Pi_A = P - P_U/8 in H8.]
  CHECKS (check_sign.py, seed 3: 39 genuine twisted-split realizations of H33, 78 rank-one eight-plane (A,X) pairs, |X| =
  12..18, nu in [0,1], chi^2 up to 0.98, complex): (a) 8.7e-15, spectra 9.4e-15, (R) 4.6e-15 (780), (3P) and (SA) 1.1e-15
  (7020 ordered pairs each), (C) 3.7e-15 (1192); 132 nested pairs, all with u_a + u_a' = 1 (twins u', u''), see entry 2.
- 06:53 entry 2 (PROVED). E8-SPERNER. In H8, for X in {Y,Z}:
  (a) N_X(a) \ N_X(a') != {} for all a != a' in A: the ten X-neighbourhoods of A form an antichain (no nesting, all distinct);
  (b) |N_X(a)| >= 2 for every a in A.
  Also (general, any realization) E8-ISO: if N_X(a) = {x} and N_A(x) = {a} then g_x = e^{it} g_a, so dim(S_A cap S_X) >= 2.
  Proof. (a) If N_X(a) is contained in N_X(a'), the left side of (3P) is an empty sum, so 9 s_a s_a' + conj(lam_a) lam_a' = 0.
  Taking moduli, u_a u_a' = 81 c_a c_a' = (1 - u_a)(1 - u_a') (|lam_a|^2 = u_a, Prop 3.75), i.e. u_a + u_a' = 1. As sum_A u = 1,
  the other eight events of A are rigid; but A has at most two rigid events (Theorem 3.1 / Cor 3.2 as used in Cor 3.62:
  three would force 12 events in the 11-event contexts). E8-ISO: Pi_X g_a = <g_x|g_a> g_x and Pi_A g_x = <g_a|g_x> g_a, so
  s_a = <psi|Pi_X g_a> = <g_x|g_a> s_x and s_x = <g_a|g_x> s_a; s_a s_x > 0 gives |<g_a|g_x>| = 1. (b) N_X(a) = {} gives
  s_a = sum_x <g_a|g_x> s_x = 0. If N_X(a) = {x}, then by (a) no a' != a is adjacent to x (else N_X(a) in N_X(a')), so
  N_A(x) = {a}, and E8-ISO gives dim(S_A cap S_X) >= 2 (g_a is not a multiple of psi since c_a < 1), against Cor 3.56(4).
  CHECK: check_sign.py records every nested pair of the 78 genuine pairs: all 132 have |9ss'+conj(lam)lam'| <= 1.4e-15 and
  u_a + u_a' = 1 to 2e-15 (there A has 8 rigid events, so (a) is not contradicted, as it must be).
- 06:53 GUIDANCE (nm_inspect.py): the nu = 1 near-miss has an antichain of A-neighbourhoods (consistent with E8-SPERNER), but
  its A-X support graph has TWO components (a hexagon a3-x6-a4-x0-a8-x7 and a (7,8) part). Prop 3.82(a): at most
  dim(S_A cap S_X) components, i.e. 2 at nu = 1 and 1 for nu < 1. So the near-miss lives only at nu = 1 (excluded in H8).
- (clock check 06:57 UTC; the two entries above labelled 06:50/06:53 were written at 06:43/06:45)
- 06:57 entry 3 (PROVED). Small structural facts in H8 (X in {Y,Z}).
  E8-TWO-A (A-side analogue of C8-TWO). |N_X(a)| = 2 implies c_a <= 1/12 (u_a >= 1/4). Hence at most three events a of A
  have |N_Y(a)| = 2 or |N_Z(a)| = 2. Proof: first component of (R): sum_{x in N(a)} c_x (3 + r_a conj(f_x)) = 1
  (r = lam/s, f = phi/s). By C8-F |phi_x|^2 <= u_x, so each term is <= 3c_x + |r_a| sqrt(c_x(1-9c_x)) <= (1 + sqrt(1+|r_a|^2))/6
  (put 9c_x = (1 - cos t)/2). With two terms, sqrt(1+|r_a|^2) >= 2, |r_a|^2 = u_a/c_a >= 3, i.e. 9c_a <= 3/4. Four such
  events would carry all of sum_A u = 1 and leave six rigid events (Theorem 3.1). [n_a = 1 is excluded by E8-SPERNER(b).]
  E8-FK (Frobenius-Koenig). (a) The 11 x 11 overlap matrix G_YZ = (<g_y|g_z>) is invertible; hence for every T in A,
  |cap_{a in T} N_Y(a)| + |cup_{a in T} N_Z(a)| <= 11 (and Y <-> Z); in particular |N_Y(a)| + |N_Z(a)| <= 11.
  (b) G_AX (10 x 11) has rank 10 with kernel C conj(b) (Prop 3.86(c)); hence |N_A(x)| + |N_X'(x)| <= 11 for x in X (X' the
  other 11-context), and |N_X(T)| >= |T| + 1 for every non-empty T in A unless b_x = 0 for all x in N_X(T).
  Proof. (a) S_Z = C psi (+) (Z-lines of the trine planes) (+) Z_R and Pi_Y maps psi -> psi, w_j -> -v_j/2, and on R the
  plane Z_R onto Y_R with matrix [[<yh1|zh1>, <yh1|zh2>],[<yh2|zh1>, <yh2|zh2>]] = [[0, tau_Z],[tau_Y, *]] of determinant
  -tau_Y tau_Z != 0 (Theorem 3.76(b)(3)); these pieces lie in mutually orthogonal reducing subspaces, so Pi_Y: S_Z -> S_Y
  is injective, both have dimension 11, and G_YZ is invertible. For T in A the rows cap_T N_Y(a) of G_YZ vanish on the
  columns cup_T N_Z(a) (a common A-neighbour of y and z makes y, z non-adjacent: triangle-freeness), and an invertible
  n x n matrix has no zero p x q submatrix with p + q > n. (b) Rows N_A(x) of G_AX' (rank 10, so all rows independent) vanish
  on the columns N_X'(x): p independent rows supported on 11 - q columns force p + q <= 11. For T in A, the columns of G_AX
  outside S = N_X(T) vanish on the rows T, so they lie in C^{A\T}; if 11 - |S| > 10 - |T| they are dependent, and the only
  dependency of the columns of G_AX is conj(b) (kernel), which then vanishes on S.
  CHECKS (check_synth.py, 18 synthetic eight-plane models of round 5, d = 20, 21, 22, 36 (A,X) pairs): the operator forms
  of E8-SIGN: Pi_A(1-2Pi_X')Pi_X(1-2Pi_X')Pi_A = Pi_A - (1-omega) l l^* (2.8e-15), Pi_A Pi_X Pi_X' Pi_A = P - P_U/8
  (6.4e-16), Pi_A Pi_X Pi_A (5.6e-16), Pi_A 2Pi_X h = nu l (1.8e-15), Pi_X(1-2Pi_X')Pi_A(1-2Pi_X')Pi_X = Pi_X - P_{X_R} + pp^*,
  p = Pi_X(2l - 2h), |p|^2 = omega (1.2e-14); G_YZ invertible in all 18 models (smallest singular value 4.1e-3).
- (clock: the entry above labelled 06:57 was written at 06:53 UTC.)
- 07:00 entry 4.
  (i) E8-MIN (PROVED, a remark that prunes future work): (3P), (SA) and E8-SIGN(a) for N N^* follow from (R), the pair
      identity (T2) [y_a^* Xi_{C(a,a')} y_a' = y_a^* diag(1/12, nu-1/4) y_a'] and sum_X xt xt^* = diag(1, omega); likewise the
      X-side forms follow from (C) and the Gram identity of Prop 3.86(b). E.g. (3P) = y_a^* Xi_{N(a)} y_a' - y_a^* Xi_C y_a'
      = (Xi_{N(a)} y_a)^* y_a' - y_a^* M_X y_a' = y_a^* (diag(1/3,nu) - diag(1/12,nu-1/4)) y_a'. So the pair system of H8 is:
      frames + (R) + (C) + the two Gram identities; (SIGN) is a convenient packaging (N = G - 2K is a partial isometry up
      to rank one), not new information. The genuinely new consequences are the zero-sum ones: E8-SPERNER.
  (ii) E8-IRR (PROVED). For x in X with n_x >= 4 and U_x < 1: |phi_x| (1 - U_x) < chi |B_x| and
      4 c_x (1 - U_x)^2 <= 4 c_x (n_x - 3 - U_x)(1 - U_x) <= chi^2 B_x^2. Hence for eta in (0,1], the X-events with n_x >= 4
      and U_x <= 1 - eta ("irregular") have total probability <= chi^2/(4 eta^2) and total sum |phi_x|^2 <= chi^2/eta^2.
      Proof: Prop 3.86(d): c(n-3-U) + (1-U)Phi^2 = chi B Phi with c(n-3-U) > 0 for n >= 4 (U < 1 is automatic for n = 4,
      Theorem 3.1); so (1-U)Phi^2 < chi B Phi <= chi|B||Phi| and c(n-3-U) <= max_Phi [chi B Phi - (1-U)Phi^2] =
      chi^2 B^2/(4(1-U)); n - 3 - U >= 1 - U; sum_x B_x^2 = 1 (b is a unit vector).
      CHECK: the general column identity c(n-3-U) + (1-U)|phi|^2 = conj(phi_x)<w_X|g_x> holds on 1146 events of 76 genuine
      pairs (check_sign.py seed 5, 2.5e-15), |w_X|^2 = omega - nu (7.2e-15); the n >= 4, U < 1 case does not occur there
      (vacuous), the bounds are one-line algebra from the identity.
  (iii) E8-NU (PROVED corollary of C8-FIFTY and C8-KAPPA). In H8, nu_X < (1 + sqrt(0.98))/2 = 0.994975 for X = Y, Z.
      Proof: for nu_X >= 1/2, t -> t + 4 nu_X (1 - nu_X - t)/(1 - t) is decreasing on [0, 1 - nu_X] (derivative
      1 - 4nu_X^2/(1-t)^2 <= 0), so omega_X' <= nu_X' + chi_X'^2 <= 4 nu_X (1 - nu_X) (C8-KAPPA); C8-FIFTY gives
      4 nu_X (1 - nu_X) > 1/50.
  GUIDANCE (resid_map.py, real pair probe at FIXED nu, chi^2 free, 25 s each; resid_map.log): best residuals
      nu = .05: 6.8e-4 (chi^2 = 0), .15: 8.3e-4 (chi^2 = 0), .3: 9.9e-4 (chi^2 = .39), .5: 6.7e-4 (chi^2 = .5 = 1 - nu,
      omega = 1), .7: 5.7e-4 (chi^2 = 0), .85: 2.6e-4 (chi^2 = 0), .95: 1.5e-4 (chi^2 = .044); free nu: 1.29e-4 at nu = 1.
      So the pair problem is closest to feasible on the BOUNDARY chi = 0, where (T3) of Lemma 3.68 holds exactly and the
      exact problem is excluded by Lemma 3.68 for nu < 1; the residual decreases towards the nu = 1 two-component
      near-miss. A pair-level proof of C8-PAIR therefore needs a ROBUST Lemma 3.68 (small chi); E8-IRR is its first step
      (irregular events are light and have small phi when chi is small).
- 07:04 entry 5.
  E8-MATCH (PROVED). In H8 there is a bijection pi: Y -> Z with <g_y|g_pi(y)> != 0 and N_A(y) cap N_A(pi(y)) = empty for
  every y in Y (so n_y + n_pi(y) <= 10). More generally the bipartite "A-disjointness graph" between Y and Z satisfies Hall's
  condition. Proof: det G_YZ != 0 (E8-FK(a), which uses Theorem 3.76(b)(1),(3): nu_Y, nu_Z > 0, <yh1|zh1> = 0,
  tau_Y, tau_Z > 0), so some permutation term prod_y G_{y,pi(y)} is non-zero; an edge y~z has no common A-neighbour
  (triangle-freeness). Note K^{YZ}_{yz} := <g_y|Pi_A|g_z> = sum_a conj(G_ay) G_az then vanishes on the matching, and
  G_YZ + 2K^{YZ} = 3 s_Y s_Z^T + 2(<g_y|l><l|g_z>) + <P_{Y_R} g_y|P_{Z_R} g_z> has rank <= 4 (generically 3+1): a (Y,Z)
  pair system of the same type as the (A,X) one (E = 0 on psi and on the trine planes, so 2<Eg_y|g_z> only sees the tail R).
  CHECK of E8-TWO-A ingredients (check_sign.py seed 13, 78 genuine pairs, 780 (a,N(a))): the identity
  sum_{N(a)} c_x(3 + r_a conj f_x) = 1 (4.0e-15); C8-F |phi_x|^2 <= u_x (max of |phi|^2 - u = -8.1e-2); the per-term bound
  Re c_x(3 + r_a conj f_x) <= (1 + sqrt(1+|r_a|^2))/6 (max excess -8.3e-2). No event with |N(a)| = 2 occurs there.
  Remark: C8-F is one line: phi_x = 2<h|g_x> = 2<l|E g_x>, so |phi_x| <= 2||E g_x|| = sqrt(u_x) (Lemma 1.1).
- 07:05 correction to entry 5: G_YZ + 2K^{YZ} = 3 (<g_y|psi><psi|g_z>) + <P_{Y_R} g_y|(1 + 2 l l^*)|P_{Z_R} g_z> has rank <= 3
  (not "<= 4"): the tail form is a bilinear form between the 2-dimensional spaces Y_R and Z_R. CHECK (check_yz.py, 12
  synthetic models, random event bases): identity to 9.5e-16; singular values 4 and 5 of G + 2K are 2e-15, the 3rd is
  not zero (0.59). So the (Y,Z) pair is a rank-3 analogue of the rank-2 (A,X) pair system, with the zero-sum
  condition G_YZ o K^{YZ} = 0 (triangle-freeness) and E8-MATCH saying K^{YZ} vanishes on a perfect matching of G_YZ's support.
- 07:07 entry 6 (GUIDANCE, nm_twoa.py). The pair-level near-miss (nu = 1, residual sum (G o K)^2 = 1.3e-4, max|G o K| = 1.8e-3)
  is NOT close to an exact solution in terms of the derived identities: with the support read off as |G| > |K|, the (R)
  first component sum_{N(a)} c_x(3 + r_a conj f_x) equals 1.064 (four events), 1.064 (three) and 1.011 (three) instead of 1;
  C8-F fails by max(|phi_x|^2 - u_x) = 2.4e-2; and its three events with n_a = 2 have c_a = 0.0867 > 1/12, against
  E8-TWO-A. So the probe residual is a weak proxy (entries with |G|, |K| both of order 0.04 are mis-assigned), and E8-TWO-A,
  E8-SPERNER, C8-F are cheap exact constraints that a better pair probe should impose (or test) directly.
- (clock: the entry labelled 07:07 was written at 07:03 UTC.)
- 07:08 entry 7 (PROVED). E8-DEG (refines E8-SPERNER(b) and E8-TWO-A). In H8, for X in {Y,Z} and a in A, with
  m_N = sum_{N_X(a)} c_x and Q_N = sum_{N_X(a)} |phi_x|^2:  m_N - 1/3 = (Q_N - nu_X) u_a/(9 c_a)  [from (R)]. Hence
  (i) a rigid (u_a = 0) => m_N = 1/3 => |N_X(a)| >= 4 (every c_x < 1/9: Y, Z have no rigid events, Cor 3.2);
  (ii) |N_X(a)| = 3 => a non-rigid and Q_N < nu_X (m_N < 1/3); (iii) |N_X(a)| = 2 => u_a >= 1/4 (E8-TWO-A).
  Proof of the displayed identity: (R) reads sum_N s_x conj(M_ax) = s_a and sum_N phi_x conj(M_ax) = nu lam_a with
  conj(M_ax) = 3 s_a s_x + lam_a conj(phi_x); the second gives F_N := sum_N s_x phi_x = -(Q_N - nu) r_a/3, and inserting it in
  the first gives 3 m_N - (Q_N - nu)|r_a|^2/3 = 1; |r_a|^2 = u_a/c_a. CHECK: (R) itself is checked (entry 1, 780 + 800
  instances); the derived scalar identity is the first component already checked in entry 5 (sum_N c_x(3 + r_a conj f_x) = 1).
  CHECK (added 07:05, check_sign.py seed 17, 80 genuine pairs): the identity m_N - 1/3 = (Q_N - nu)u_a/(9c_a) holds to
  1.4e-14 (800 instances); all 640 rigid instances there have |N(a)| >= 4 and m_N = 1/3 (8.9e-16).

================================================================================================================
## FINAL REPORT (first version written 07:06 UTC; deadline 07:39:26)

### Outcome
H8 is NOT excluded and Conjecture C8-PAIR is NOT proved. New exact constraints on H8 (all PROVED, all checked):
E8-SIGN (packaging of the pair system), E8-SPERNER (antichain of X-neighbourhoods, sizes >= 2), E8-DEG / E8-TWO-A
(degree-probability constraints on A), E8-FK and E8-MATCH (two-context constraints from the invertibility of G_YZ),
E8-IRR (irregular X-events are light when chi is small), E8-NU (nu_X < 0.994975). Guidance: the pair-level near-miss
lives at the excluded boundary nu = 1 and violates E8-TWO-A, C8-F and (R) at the 1e-2 level; at fixed nu < 1 the best
pair residuals are 1.5e-4 .. 9.9e-4, smallest on the boundary chi = 0 and as nu -> 1.

### What remains open (exactly)
(O1) H8 in all three dimensions d = 20, 21, 22 (d = 20 = (i-gen) of Theorem 3.70).
(O2) C8-PAIR: no pair (A,X) with |A| = 10, |X| = 11 satisfies: G = U_A^* D U_X, 2K = U_A^* D' U_X (D, D' as in the setup),
     G o K = 0, s > 0, 0 < nu < 1, chi > 0, omega <= 1. Known necessary conditions now: (R), (C), Gram identities,
     antichain with |N(a)| >= 2, E8-DEG, Sperner-type identities (3P)/(SA)/(O)/(T2), C8-RAYS/SPARSE/WIDE structure of D_X,
     C8-F, C8-TWO, C8-S, connectivity of the support (Prop 3.82(a)), and, from the full H8, nu_X < 0.994975, omega_X > 1/50.
(O3) The (Y,Z) pair system (rank-3 analogue, entry 5) has not been analysed beyond E8-FK/E8-MATCH.

### Claims (ids used in the StructuredOutput)
E8-SIGN (PROVED; entry 1), E8-MIN (PROVED remark; entry 4(i)), E8-SPERNER + E8-ISO (PROVED; entry 2),
E8-TWO-A and E8-DEG (PROVED; entries 3, 7), E8-FK (PROVED; entry 3), E8-MATCH and the (Y,Z) rank-3 identity (PROVED;
entry 5 + correction), E8-IRR (PROVED; entry 4(ii)), E8-NU (PROVED from verified C8-KAPPA, C8-FIFTY; entry 4(iii)),
PRIOR-C8F (re-derived one line: |phi_x| = 2|<l|E g_x>| <= 2||E g_x|| = sqrt(u_x)), PRIOR-R (= (R), re-derived in entry 1),
E8-NM (NUMERICAL guidance: near-miss at nu = 1, two components, violates derived identities), E8-RMAP (NUMERICAL guidance).

### Dead ends
- (3P), (SA), (O) and the NN^* form of E8-SIGN carry no information beyond (R) + (T2) + frames (E8-MIN); likewise the
  global identity sum_x [c_x(n_x - 3 - U_x) + (1 - U_x)|phi_x|^2] = chi^2 is a tautology given (R).
- Frobenius-Koenig / matching counts (E8-FK, E8-MATCH) give only n_y + n_pi(y) <= 10, |N_Y(a)| + |N_Z(a)| <= 11: no
  contradiction with the lower bounds (sum_a (|N_Y(a)| + |N_Z(a)|) >= 54 from E8-DEG).
- X-side Sperner: nesting N_A(x) in N_A(x') only gives one complex equation xi_x^* T xi_x' = 0 (T = [[9/4,0,0],[0,1/4,
  sqrt(nu) chi],[0,0,1/4]]), not a contradiction (3-vector frames are not rigid like the 2-vectors y_a).
- A robust (small-chi) version of Lemma 3.68 stalls: steps 4-5 use exact rigidity (Theorem 3.1), which has no quantitative
  form; E8-IRR controls irregular events but not near-rigid ones.
- The pair probe's residual is a weak proxy (E8-NM): its best points are not near exact solutions.

### Next ideas
1. Re-run the pair probe with E8-SPERNER, E8-DEG, C8-F and (R) imposed exactly (they are cheap), at fixed nu < 1 and with
   connectivity; if the floor stays >= 1e-4, try an exact certificate (interval/SOS) for a fixed support class only where
   E8-DEG leaves few A-degree sequences (no brute-force enumeration: use the antichain + degree constraints to reduce).
2. Analyse the (Y,Z) pair system (rank 3, tail Gram [[0, tau_Z],[tau_Y, rho]]) like the (A,X) one: its (R)/(C) analogues,
   its Sperner identity 2<g_y|Pi_Z Pi_A|g_y'> = (9/4)ss' + (1/4)(conj(a)a' + conj(b)b') + sqrt(nu_Y) chi_Y conj(b_y) a_y', and
   couple with E8-MATCH (K^{YZ} = 0 on a perfect matching).
3. Couple the two A-pairs through the shared y_a: (R_Y) and (R_Z) for the same y_a, with |N_Y(a)| + |N_Z(a)| <= 11.
4. Quantitative near-rigidity: a lower bound u_x >= u_0 > 0 for X-events or u_a for non-rigid A-events would make
   Lemma 3.68 robust and, with E8-IRR, would bound chi_X from below.
- 07:08 entry 8 (GUIDANCE, fixsup.py). Freezing the near-miss support S = {|G| > |K|} (30 edges) and minimising the smooth
  residual r = (K on S, G off S) by LM on O(10) x O(11) with nu, kappa^2 free: the residual stays at 2.58e-3 (sum of
  squares; max entry 8.7e-3; start 2.87e-3, max min(|G|,|K|) = 8.8e-3), nu stays 1, kappa^2 = 0. So the near-miss is
  not near an exact solution with its own support. Count (real case): unknowns 45 + 55 + 2 minus the O(8) gauge acting on
  the eight trine coordinates of both bases (C, K are invariant) = 74; a frozen support gives 110 equations (one per entry).
  Exact pair solutions with |X| = 11 therefore need >= 36 dependencies among the support equations (complex case: 138
  unknowns after U(8) and event phases, 220 real equations). This is a heuristic for C8-PAIR, not a proof.
  CAVEAT (07:09): the same count for the genuine rank-one eight-plane pairs of the H33 test realizations (|X| = 12:
  45 + 66 + params - 28 ~ 85 unknowns, 120 support equations) is also overdetermined, yet exact solutions exist (there A
  has 8 rigid events). So dependencies do occur and the count is NOT evidence for C8-PAIR; only the failure of the local
  refinement is informative (and only about this near-miss).

### Final report, addendum (07:10 UTC)
- Added after the first version: entry 8 (frozen-support refinement: the near-miss is not near an exact solution with its own
  support; the equation count is not evidence, see CAVEAT). Claim id E8-FROZEN (NUMERICAL guidance).
- Citation check: "Y, Z have no rigid events; A has at most two" is Corollary 3.2 (03-dimension-19.md) with Theorem 3.1;
  used in E8-SPERNER(a), E8-TWO-A, E8-DEG(i) and E8-IRR.
- Next idea 4 sharpened: 01-basic-bounds.md (remark after Theorem 3.1) records a STABILITY version of Theorem 3.1 /
  Corollary 3.2 with a non-explicit epsilon ("probability above (1 - eps)/9"). An explicit eps would make the small-chi
  (robust) version of Lemma 3.68 steps 4-5 possible; with E8-IRR this is the most direct route to a lower bound on chi_X in H8,
  and through C8-KAPPA to bounds nu_Z >= ..., nu_Y + nu_Z <= 1 - ... .
- Files (all in round7/eight3/): NOTES.md (this log), check_sign.py (genuine-pair identity checks, seeds 3/5/8/13/17),
  check_synth.py (operator identities and G_YZ invertibility on round-5 synthetic models), check_yz.py ((Y,Z) rank-3
  identity), nearmiss.py + nearmiss_best.npy, nm_inspect.py, nm_twoa.py, fixsup.py + fixsup_out.npy (near-miss guidance),
  resid_map.py + resid_map.log (fixed-nu residual map).
- 07:09 final report complete (first version + addendum above); returned via StructuredOutput. Stopped exploring before the deadline.
