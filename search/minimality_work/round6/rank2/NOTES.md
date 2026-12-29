# round6 / rank2 -- RANK TWO ON A 10-EVENT CONTEXT

START: Thu Dec 24 17:51:07 UTC 2026
DEADLINE: 19:01:07 UTC 2026-12-24 (70 minutes working time)

## Log

- 17:51 started; reading CONTEXT2-6, exclusions/13 (3.52-3.83), round4/rank1, round5/seven.
- 17:56 read everything. Plan: (1) rank-two calculus RK2-ID for n_t = 7 (structure of R, Gram without defect, triple
  identity as negativity of T + T^* on L, u_a = zeta_a^* Omega_L zeta_a, edge/row/column/reality/Gram identities);
  (2) RK2-HALF: kernel vectors of E in one context give principal cosines 1/2 in the pair of the other two
  (Lemma 3.74(b) applied to any context) -> SEV-HALF8 sub-cases in (10,10,x); (3) generic sub-case; (4) n_t in {5,6}.

### entry 2 (18:01 UTC) RK2-ID: rank-two calculus with seven planes (PROVED; checks check_rk2.py, 40 synthetic models)
Setting: positive realization, A a 10-event context, Y, Z the others (any sizes), r = rank E|S_A = 2, n_t = 7.
U = ker E cap A' = U_0 (dim 7), T_k = span(u_k, p_{u_k}) the seven common trine planes (Lemma 3.74(c)),
R = (C psi + T_1 + ... + T_7)^perp, L = A' - U.
(a) R reduces Pi_A, Pi_Y, Pi_Z; L = S_A cap R; X_R := S_X cap R has dim |X| - 8 (X = Y, Z); on R: Pi_A = P_L,
    Pi_X = P_{X_R}, E_R := E|_R = P_L + P_{Y_R} + P_{Z_R} - 3/2.
(b) (Gram, no defect) Pi_A Pi_X Pi_A = P + P_U/4 + M_X, M_X := P_L Pi_X P_L (2x2 on L). [kappa_X = P_U(Pi_X - Pi_Xc)P_L = 0]
(c) (triple) T := P_L Pi_Y Pi_Z P_L has tr T = -1/8 (real), and G := P_L E^2 P_L = P_L/4 + T + T^*, tr G = 1/4,
    G > 0 on L (rank two). Hence T + T^* is NEGATIVE DEFINITE on L with eigenvalues in (-1/4, 0) summing to -1/4:
    -||l||^2/4 < Re<Pi_Y l|Pi_Z l> < 0 for every nonzero l in L (Pi_Y L, Pi_Z L 'almost orthogonal', obtuse).
(d) (frame) zeta_a := P_L g_a: sum_a zeta_a zeta_a^* = 1_L, sum_a s_a zeta_a = 0, E g_a = E_R zeta_a and
    u_a = 1 - 9c_a = zeta_a^* Omega_L zeta_a, Omega_L := 4G = 1_L + 4(T + T^*) (trace 1, eigenvalues eps_1 + eps_2 = 1,
    both > 0). Equivalently, with rho_a = zeta_a/s_a:  c_a = 1/(9 + rho_a^* Omega_L rho_a).  a rigid <=> zeta_a = 0.
(e) (edge) phi_x := 2 P_L E g_x = 2 P_L E_R theta_x (theta_x := P_R g_x in X_R) for x in X; <g_a|g_x> = 3 s_a s_x
    + <zeta_a|phi_x> on edges a ~ x.
(f) (row) J_X := 2 P_L E Pi_X P_L, J_Y = M_Y + 2T^*, J_Z = M_Z + 2T, and 2 P_L E Pi_X g_a = J_X zeta_a; for a in A
    3c_a(1 - 3 f_X(a)) = zeta_a^* J_X zeta_a - sum_{x in N_X(a)} |<phi_x|zeta_a>|^2.
(g) (column) for x in X, N = N_A(x), Lambda_N = sum_{a in N} zeta_a zeta_a^*:
    3c_x(1 - 3 f_A(x)) = 2 theta_x^* E_R P_L theta_x - phi_x^* Lambda_N phi_x.
(h) (reality) zeta_a^* T zeta_a is real for every a in A; theta_y^* (P_{Z_R} P_L - P_L P_{Z_R}) theta_y = 0 for y in Y
    (and Y <-> Z).
(i) (Gram) a != a' with N_X(a) cap N_X(a') empty: (3/4) s_a s_a' + zeta_a^* (M_X - 1/4) zeta_a' = 0.
    Also H_Y + H_Z = P_L E P_L (H_X := M_X - 1/4), and pairs uncovered in both Y and Z have
    zeta_a^* E zeta_a' = -(3/2) s_a s_a'.
(j) (no (T3)) the rank-two analogue of (T3), Pi_X (2E - 1) P_L = 0, is IMPOSSIBLE: for X = Y it reads
    Pi_Y Pi_Z L = 0, which gives T = 0 against tr T = -1/8 (likewise X = Z). So Lemma 3.68's column-sign mechanism
    has no rank-two analogue with seven planes.
PROOFS.
(a) Lemma 3.74(c): T_k pairwise orthogonal, reduce the three projectors; T_k perp psi (3.74(a)); Pi_X psi = psi. So
 C psi + sum T_k and R reduce them. S_A = C psi + U + L; U subset sum T_k; L perp psi, U, and L perp p_{u_k} because
 Pi_A p_{u_k} = 0 (u_k in U_0) means p_{u_k} perp S_A. So L subset R. S_A cap R^perp contains C psi + U (dim 8),
 S_A cap R contains L (dim 2), and S_A = (S_A cap R) + (S_A cap R^perp) as R reduces Pi_A: equalities. Each T_k meets S_X
 in a line, so S_X cap R^perp = C psi + 7 lines and dim X_R = |X| - 8. psi perp R gives E_R.
(b) S_A = C psi + U + L. Pi_X psi = psi; for u in U, Pi_X u in sum T_k and <u'|Pi_X u> = <u'|u>/4 (Lemma 3.74(b));
 for l in L, Pi_X l in R (R reduces Pi_X), orthogonal to psi and U. So no cross terms.
(c) Lemma 3.74(d) with r = 2. tr(Pi_A Pi_Z Pi_Y) = 0 too, so tr T is real. For l in L: El = (Pi_Y + Pi_Z - 1/2)l
 (Pi_A l = l, Pl = 0) and (Pi_Y + Pi_Z - 1/2)^2 = Pi_Y Pi_Z + Pi_Z Pi_Y + 1/4: G = P_L/4 + T + T^*. r = 2 means E is
 injective on L, so G > 0, and tr G = 1/2 - 1/4. Eigenvalues of T + T^* = (eigenvalues of G) - 1/4 lie in (-1/4, 0).
(d) (g_a) ONB of S_A with L subset S_A perp psi; E vanishes on psi and U; Lemma 1.1: u_a = 4||E g_a||^2 = 4 zeta_a^* G zeta_a.
(e) edge formula (step 1 of Lemma 3.54): <g_a|g_x> = 3 s_a s_x + 2<E g_a|g_x> = 3 s_a s_x + 2<zeta_a|E g_x> and
 E g_x = E_R theta_x (E = 0 on the trine planes and on psi; R reduces E).
(f) For g in S_A, Pi_X g = s psi + Pi_X(U-part) + Pi_X zeta; E psi = 0, E Pi_X(U-part) in sum T_k perp L, so
 2 P_L E Pi_X g = 2 P_L E_R P_{X_R} zeta = J_X zeta. J_Y = 2 P_L(P_Y + P_Z - 1/2)P_Y P_L = M_Y + 2 P_L P_Z P_Y P_L.
 Row: expanding psi in the X-basis, s_a = 3 s_a f + <zeta_a|S1>, S1 = sum_{x in N} s_x phi_x; expanding V eta
 (V := 2 Pi_X E P_L, eta in L) in the X-basis: <eta|J_X zeta_a> = <V eta|g_a> = sum_{x in N} <eta|phi_x>(3 s_x s_a
 + <phi_x|zeta_a>); take eta = zeta_a and insert the first identity.
(g) expand psi and P_L g_x = sum_a zeta_a <g_a|g_x> in the A-basis: s_x = 3 s_x f + <phi_x|S2>, S2 = sum_N s_a zeta_a;
 P_L g_x = 3 s_x S2 + Lambda_N phi_x; take <phi_x| . >: <phi_x|P_L g_x> = 3 s_x <phi_x|S2> + phi^* Lambda phi, and
 <phi_x|P_L g_x> = 2<g_x|E P_L g_x> = 2 theta_x^* E_R P_L theta_x.
(h) the left sides of (f), (g) and the Lambda/sum terms are real; zeta^* J_Y zeta real <=> zeta^* T^* zeta real.
 For theta in Y_R: theta^*[E_R, P_L]theta = theta^*[P_Z, P_L]theta.
(i) <g_a|Pi_X|g_a'> = sum over common X-neighbours = 0; by (b) it is s s' + (0 - s s' - zeta^* zeta')/4 + zeta^* M_X zeta'.
 Sum of (b) for Y and Z gives the second claim (F = Pi_A + Pi_Y + Pi_Z, <g_a|F|g_a'> = 0 when uncovered in both).
(j) P_Y(2E_R - 1)l = P_Y(2P_Y + 2P_Z - 2)l = 2 P_Y P_Z l for l in L.
CHECKS (check_rk2.py): 40 synthetic models (general random tails solving the triple constraint by Newton: (n,k) =
 dim R, dim C_R in {(4,2),(5,2),(6,2),(5,3),(6,3),(6,4),(7,4)}, real and complex; and the (B,C) pair of the rank-one
 seven-plane model synth_bc.py, x = 10, 11, 12, real/complex, minimal/wide): rank 2, n_t = 7 in all; (a)-(c), (f) J-form,
 per-vector forms of (d), (f), (h): all errors <= 1.6e-14; T + T^* negative definite with eigenvalues in (-1/4, 0) in
 all 40. Event-level statements (rows, columns, Gram, reality for events) are re-writings of the verified general
 edge/row identities (SEV-GD, Lemma 3.59) and have no event-level instance (no realization with r = 2, n_t = 7).

### entry 3 (18:03 UTC) RK2-HALF (general) and RK2-RED (trichotomy in (10,10,x)) (PROVED; checks in check_rk2.py)
RK2-HALF. In any realization (any sizes), let X be a context, Y, Z the others, K_X = ker E cap X' (X' = S_X - psi).
For w in K_X put p_w = (Pi_Y - Pi_Z)w. Then N_w = span(w, p_w) is a plane reducing Pi_Y and Pi_Z, on which they are
the rank-one projectors onto y_w = (w/2 + p_w)/||w||, z_w = (w/2 - p_w)/||w|| (<y_w|z_w> = -1/2, y_w + z_w = w/||w||);
orthogonal w, w' give orthogonal planes. Hence 1/2 is a principal cosine of (Y', Z') of multiplicity >= dim K_X.
N_w is a common trine plane iff Pi_X p_w = 0.
Proof. Lemma 3.74(b) uses only Ew = 0, w in X', so it holds for any context X: Pi_Y w = w/4 + p_w/2,
Pi_Y p_w = (3/8)w + (3/4)p_w, ||p_w||^2 = (3/4)||w||^2, p_w perp psi, and the Z-formulas with -p_w. In the orthonormal
basis (w, (2/sqrt3)p_w)/||w|| of N_w, Pi_Y = [[1/4, sqrt3/4],[sqrt3/4, 3/4]] = projector onto (1/2, sqrt3/2), Pi_Z the
projector onto (1/2, -sqrt3/2). For orthonormal w, w' in K_X: <w|p_w'> = 0 (eigenvalues -1/2 and 1/2 of Pi_Y + Pi_Z - 1),
<p_w|p_w'> = (3/4)<w|w'> = 0. So the y_{w_i} (resp. z_{w_i}) over an ONB of K_X are orthonormal vectors of Y' (Z') with
Pi_Y Pi_Z y = Pi_Y(-z/2) = y/4: eigenvalue 1/4 of the compression of Pi_Z to Y' with multiplicity >= dim K_X.
The last sentence: if Pi_X p_w = 0, the plane reduces Pi_X too (Pi_X w = w), and the three act as projectors onto lines
at 60 degrees (Lemma 3.74(a)); conversely a common trine plane is killed by Pi_X off its X-line.
Check: check_rk2.py prints dim(ker E cap X') and the multiplicity of 1/2 for all three pairs of all 40 models:
mult >= dim K in all cases (bc models: dim K_Y = 8 for the rank-one context, mult(A',Z') = 8 = SEV-BC1).

RK2-RED (trichotomy). Positive realization of (10,10,x), x in {10,11,12}; A a 10-event context with r_A = 2, n_t(A) = 7;
B the other 10-event context, C the third (|C| = x); notation of entry 2, B_R = S_B cap R (dim 2), C_R (dim x - 8).
(1) T_1..T_7 are common trine planes of B and of C; E = 0 on their B- and C-lines, so r_B <= 2, r_C <= x - 8,
    dim(ker E cap B_R) = 2 - r_B, dim(ker E cap C_R) = x - 8 - r_C, and 7 <= n_t(B) <= 9 - r_B.
(2) If r_B = 1: B is a rank-one 10-context with exactly seven planes (Theorem 3.76(a)) - the rank-one seven-plane case
    of Proposition 3.78 with B in the role of A (and 3.78(f) is consistent: A then has rank two and seven planes).
(3) If ker E cap C_R != 0: C has a near-trine plane N_w subset R (w in ker E cap C_R) that reduces Pi_A, Pi_B but NOT
    Pi_C; 1/2 is a principal cosine of (A', B') of multiplicity >= 8, so SEV-HALF8 applies to (A,B) and to (B,A):
    D_B^A and D_A^B are disconnected, (T2) of Lemma 3.68 holds for (A,B) and (B,A) with one line each, and some A-B
    degree is >= 4. For x = 10 this case is exactly r_C = 1: C is rank one with seven planes (Prop. 3.78 for C).
(4) Otherwise ('generic'): r_B = 2 and E is injective on C_R (r_C = x - 8); B is again rank two with n_t(B) = 7, and
    for x = 10 all three contexts are rank two with the same seven planes and E injective on each 2-dim tail.
Proof. (1) The T_k reduce all projectors and carry trines; Lemma 3.74(a): E = 0 on T_k. S_B = C psi + (7 lines) + B_R with
 B_R = S_B cap R of dim 10 - 8 (entry 2(a) for B), and E reduces along R, so E|S_B has rank = rank of E on B_R; same
 for C. Lemma 3.74(c) for B: every common trine plane meets S_B in a line of U_0(B), orthogonal planes in orthogonal
 lines, so n_t(B) >= 7, and n_t(B) <= 9 - r_B. r_B >= 1 since tr Omega_B = 1 (Lemma 3.59).
 (2) Theorem 3.76(a): a rank-one 10-context of (10,10,x) has exactly seven planes.
 (3) ker E cap C' contains the seven trine C-lines and ker E cap C_R (orthogonal, as C_R subset R), so dim K_C >= 8 and
 RK2-HALF gives multiplicity >= 8 = |A| - 2 for (A', B') (same principal cosines for (B', A')). S_A cap S_B = C psi
 (Cor 3.56(3) for x = 10, 11; Cor 3.66(d) for x = 12). SEV-HALF8 (verified round 5) gives the claims. N_w does not reduce
 Pi_C: otherwise it is a common trine plane (RK2-HALF, last sentence) meeting S_A in a line of N_w cap S_A subset
 R cap S_A = L, while every common trine plane meets S_A in a line of U_0 subset U perp L (Lemma 3.74(c)).
 For x = 10: r_C <= 2 - 1 = 1 and r_C >= 1 (tr Omega_C = 1).
 (4) is the complement of (2) and (3); n_t(B) = 7 from (1) with r_B = 2; for x = 10, r_C = 2 and n_t(C) = 7 likewise.
CONSEQUENCE. In (10,10,10): a 10-context with r = 2 and seven planes exists iff either the rank-one seven-plane case
 occurs (for B or C) or all three contexts are rank two with the same seven common trine planes and E injective on
 each tail. Excluding r = 2, n_t = 7 in (10,10,x) is therefore EQUIVALENT to excluding the rank-one seven-plane case
 together with the generic case (4) [for x = 11, 12 plus case (3) with r_C >= 1 and a near-trine plane of C].

### entry 4 (18:06 UTC) MB (matching bound) and LC (light cone): a substitute for GP8 in two dimensions (PROVED)
Setting: any positive realization, A a context with |A| = 10, X another context (any size). Put
Y_X := Pi_A Pi_X Pi_A - Pi_A/4 - (3/4)P (Hermitian, supported on A', eigenvalues kappa_j^2 - 1/4 over the nine principal
cosines of (A', X'); kappa = 0 for an A-sector direction). For a != a': <g_a|Y_X|g_a'> = <g_a|Pi_X|g_a'> - (3/4)s_a s_a',
which is -(3/4) s_a s_a' on every D_X-edge (no common X-neighbour). Let delta_a = 1/9 - c_a (sum_A delta = 1/9).
(MB) If D_X contains a matching M with m edges, then
     sum_j |kappa_j^2 - 1/4| = tr|Y_X| >= (3/2) sum_{aa' in M} sqrt(c_a c_a') >= (3/2)(m/9 - delta(V(M))) >= (m - 1)/6.
     More generally tr|Y_X| >= (3/2) sum_e w_e sqrt(c_a c_a') for every fractional matching w of D_X.
     Proof. k_a := <g_a||Y_X||g_a> >= 0 and sum_a k_a = tr(Pi_A |Y_X|) = tr|Y_X| (Y_X psi = 0, Y_X supported in S_A).
     Writing Y_X = |Y|^{1/2} S |Y|^{1/2} with S = sign(Y_X) (||S|| <= 1, commuting), Cauchy-Schwarz gives
     (3/4)s_a s_a' = |<g_a|Y_X|g_a'>| <= sqrt(k_a k_a') <= (k_a + k_a')/2 on D_X-edges. Sum over M (disjoint edges):
     tr|Y_X| >= sum_M (k_a + k_a') >= (3/2) sum_M sqrt(c_a c_a'). sqrt(c c') >= min(c, c') = 1/9 - max(delta, delta')
     >= 1/9 - delta_a - delta_a'; sum over M and use delta(V(M)) <= 1/9.
     In the rank-two seven-plane case only the two tail cosines contribute: tr|Y_X| = |kappa_8^2 - 1/4| + |kappa_9^2 - 1/4|.
(MB-) If all nine principal cosines of (A', X') are < 1/2 (in the seven-plane rank-two case: both tail cosines < 1/2,
     i.e. H_X = M_X - 1/4 < 0), then tr|Y_X| = sum_j (1/4 - kappa_j^2) < 1/2 [two terms: < 1/2], so D_X has NO MATCHING
     OF SIZE 4 (m - 1)/6 < 1/2.  [In rank one (GP8): nu < 1/4 => D_X has no edge at all if connected... GP8 is stronger
     there; MB is the two-dimensional replacement.]
(LC) [WITHDRAWN as drafted: the first draft of this item was garbled (unfinished sentences about ker Q). It is not used
     anywhere and is not claimed.]

### entry 5 (18:10 UTC) RK2-DEG: degrees <= 3 force tr|Y_X| >= 1/2 (PROVED, general; any rank)
THEOREM RK2-DEG. Positive realization of an open partition, A a 10-event context, X another context (any size).
If |N_X(a)| <= 3 for all a in A and |N_A(x)| <= 3 for all x in X, then D_X (on A: a ~ a' iff N_X(a), N_X(a') disjoint)
has a matching of size >= 4, and therefore (MB)
    tr|Y_X| = sum_{j=1}^9 |kappa_j^2 - 1/4| >= 1/2      (kappa_j the principal cosines of (A', X')).
[A perfect matching would give >= 2/3.] In the rank-two (or rank-one) seven-plane case only the two tail cosines
contribute: |kappa_8^2 - 1/4| + |kappa_9^2 - 1/4| >= 1/2. Contrapositive: if tr|Y_X| < 1/2 (e.g. both tail cosines
< 1/2, or both in (1/2, 1) with kappa_8^2 + kappa_9^2 < 1, or one-line pairs with nu < 3/4), some A-X degree is >= 4.
Proof. (1) min degree of D_X >= 3: a shares an X-neighbour with at most sum_{x in N_X(a)} (|N_A(x)| - 1) <= 6 others.
 (2) If D_X had no matching of size 4: Tutte-Berge gives S subset A with o(D_X - S) >= |S| + 4 (o = number of odd
 components). A vertex in a component K of D_X - S has degree <= |K| - 1 + |S|, so |K| >= 4 - |S|. |S| = 0: >= 4 odd
 components of size >= 5 (20 > 10); |S| = 1: >= 5 of size >= 3 (15 > 9); |S| = 2: >= 6 of odd size >= 3 (18 > 8);
 |S| >= 4: |S| + 4 <= 10 - |S| fails. So |S| = 3, D_X - S is 7 isolated vertices, each D_X-adjacent to all of S.
 (3) Then no x in X is adjacent to both an event of S and an event of A - S (such pairs are D_X-edges: disjoint
 X-neighbourhoods). Every x has an A-neighbour (s_x = sum_a <g_x|g_a> s_a > 0). So the A-X support splits into the
 two non-empty parts S + N_X(S) and (A - S) + N_X(A - S) with no edges between them: disconnected, against
 Proposition 3.82(a) (S_A cap S_X = C psi by Corollary 3.62, so the support is connected). Hence a 4-matching exists.
 (4) MB with m = 4: tr|Y_X| >= (3/2)(4/9 - 1/9) = 1/2.
REMARKS. (i) For one-line pairs (SEV-HALF8: eight cosines 1/2 and kappa_9^2 = nu) RK2-DEG gives degree >= 4 unless
 nu >= 3/4; GP8 gives it for all nu (stronger there). (ii) RK2-DEG is a genuinely two-dimensional replacement of GP8: it
 needs no one-line structure, only the D_X-edge identity <g_a|Y_X|g_a'> = -(3/4)s_a s_a', Cauchy-Schwarz with |Y_X|,
 the deficit budget sum_A delta = 1/9, Tutte-Berge and the connectivity of the support. (iii) Checks: check_mb.py
 (18 (A,X) cases of the test realizations: D-edge identity 1.6e-15, sum_a k_a = tr|Y| 1.1e-15, Cauchy-Schwarz,
 MB inequality with the maximum matching of D_X: all hold; mostly vacuous, D_X has <= 3 edges there).

### PAUSE NOTICE (18:36 UTC)
External pause 18:11 - 18:35 UTC (24 min). Working time used before it: 20 min. REVISED DEADLINE: 19:25 UTC.
Corrections made now: the clock times in the headings of entries 3-5 were ahead of the real clock (now fixed to the
real write times 18:03, 18:06, 18:10); item (LC) of entry 4 was an unfinished draft and is withdrawn.
Numerical guidance before the pause (opt_trY.py, local SLSQP, NOT a proof): max over tails of min over the three pairs of
tr|Y| = 0.5236 (dim C_R = 2), 0.5269 (dim C_R = 3). So RK2-DEG's bound 1/2 just fails to exclude 'all degrees <= 3'.
PLAN: sharpen RK2-DEG by duality tr|Y| >= |tr(VY)|, V supported on D_X, ||V|| <= 1; prove an upper bound for the tails.

### entry 6 (18:49 UTC) sharpening plan and two facts
(DUAL) For every symmetric W >= 0 supported on D_X-edges with row sums r_a <= c_a: tr|Y_X| >= (3/4) sum_{a,a'} W_aa'.
  Proof: V := D_c^{-1/2} W D_c^{-1/2} is supported on D_X, V s = r/s <= s entrywise with s > 0, so ||V|| <= 1 (Schur test);
  tr|Y| >= |tr(V Y)| = (3/4) s^T V s = (3/4) sum W (Y in the A-basis is -(3/4)s_a s_a' on D_X-edges).
  Max of sum W over such W = 1 - def, def := max over D_X-independent I (I = empty allowed) of c(I) - c(N_D(I))
  (transportation duality on the bipartite double cover + symmetrisation). So tr|Y_X| >= (3/4)(1 - def_c(D_X)); in
  particular >= 3/4 if c(I) <= c(N_D(I)) for every D_X-independent I.
(VERTEX) For tails A_R, B_R 2-dim, common vertex B: with K = K_AB, K' = K_BC, minimal Re tr(K_AB K_BC K_CA) over all PSD
  completions is -Phi, Phi = ||s X s'||_1 - ||X||_2^2, X = K K' (closed form in phi_two.py, checked 3e-16). The triple
  constraint needs Phi >= 1/8. Numerical guidance (grid, NOT a proof): D >= 3/4 => D' <= 0.561; max-min = 0.66662.

### entry 7 (18:55 UTC) KEY OBSERVATION (being proved)
Numerically (dual_guid2.py): D_AB >= 7/12 seems to force D_AC + D_BC < 7/6 for the tails (Lagrangian dual bound, any
dim C_R). [CORRECTION 18:58: this entry first said '<= 0.9975'. That was only the best value of a local search on the dual
and is WRONG as an upper bound: true tails with D_AB >= 7/12 reach D_AC + D_BC = 1.0650 (check_tail3.py). The rigorous
statement is the one certified by bb_tail.py: D_AC + D_BC <= 7/6 - 0.001 = 1.1657.] And (DUAL) gives D > 7/12 for every pair when all degrees are <= 3 (to be proved case by case). Together:
r = 2, n_t = 7 in (10,10,x) forces a cross-degree >= 4. Writing a rigorous branch and bound (bb_tail.py) for the first part.

### entry 8 (18:57 UTC) RK2-DEG+ (PROVED), RK2-TAIL3 (COMPUTER-ASSISTED), RK2-DEG3 (THEOREM, uses both)
RK2-DEG+. Positive realization of an open partition, A a 10-event context, X another context, all A-X degrees <= 3
(|N_X(a)| <= 3 and |N_A(x)| <= 3). Then tr|Y_X| = sum_{j<=9} |kappa_j^2 - 1/4| > 7/12.  (supersedes RK2-DEG's 1/2)
Proof. D = D_X, B_ab = |N_X(a) cap N_X(b)|, delta = 1/9 - c >= 0, sum_A delta = 1/9. A has <= 2 rigid events (Cor 3.62).
 (0) (DUAL), entry 6: tr|Y_X| >= (3/4)(1 - def), def = max over D-independent I of c(I) - c(N_D(I)) (I = empty gives 0).
     Duality: max-flow min-cut on the bipartite double cover gives max sum W = 1 - max_{S'} [c(S') - c(N(S'))] over all S';
     symmetrise W. With I = S' - N(S') (D-independent) one has N(I) subset N(S') - S', so
     c(S') - c(N(S')) = c(I) - c(N(S') - S') <= c(I) - c(N(I)).
 (1) sum_{b != a} B_ab = sum_{x in N(a)} (|N_A(x)| - 1) <= 6, and B_ab >= 1 unless ab is a D-edge.
 (2) If def < 2/9, done: tr|Y_X| > (3/4)(7/9) = 7/12. Otherwise take I with c(I) - c(S) >= 2/9, S = N_D(I), i = |I|,
     j = |S|, I cap S empty. c(I) - c(S) <= (i-j)/9 + delta(S), and delta(S) < 1/9 (else all >= i >= 3 events outside S are
     rigid; i >= 2 + j - ... see below), so i - j + 1 > 2, i >= j + 2. Each a in I has B_ab >= 1 for the 9 - j events
     b outside S, so j >= 3 by (1). With i + j <= 10: (j,i) in {(3,5),(3,6),(3,7),(4,6)}.
     [delta(S) = 1/9 would make the 10 - j >= i events outside S rigid; c(I) - c(S) >= 2/9 with c(I) <= i/9 gives i >= 2, and
      j >= 3, i >= j + 1 >= 4 rigid events: impossible. So delta(S) < 1/9.]
 (3) j = 3: T = A - S has 7 events; equality in (1) for a in I: a has three X-neighbours, whose A-neighbourhoods are
     triples inside T, B_ab = 1 on T - a, B_as = 0. An event t in T - I (at most two of them) meets every a in I in exactly
     one block, all these blocks are triples inside T; they contain 2 I-events, or 1 (then the block is {t,t',a}). i = 6:
     3 blocks; i = 5 (odd): 2 + 2 + 1, 3 blocks (or more). So t's X-neighbours are all of this kind, and no X-event joins T
     to S: the A-X support is disconnected, against Prop 3.82(a). So j = 3 is impossible.
 (4) j = 4, i = 6: T = A - S = I. For a in T let tau_a, q_a, r_a be the numbers of X-neighbours x with |N_A(x) cap T| = 3, 2, 1.
     2 tau_a + q_a = sum_{b in T-a} B_ab in {5, 6} and tau_a + q_a + r_a <= 3 give (tau,q,r) = (2,1,0) or (3,0,0), so the
     2-blocks are disjoint pairs, n_2 of them, and 3 n_3 = sum tau_a = 18 - 2 n_2: n_2 in {0,3}. n_2 = 0 disconnects T from S.
     So n_2 = 3: T = three pairs P_1, P_2, P_3, P_k = N_A(x_k) cap T, N_A(x_k) = P_k or P_k + {s_k}, s_k in S, and these are
     the only X-events joining T to S. So all pairs T x S except P_k x {s_k} are D-edges. If s_1 = s_2 = s_3 = s all exist, the
     (at most three) X-neighbours of s are the x_k, so S - s is cut off from T + s: disconnected. So (renaming, and giving
     missing s_k any values) either (alpha) s_1, s_2, s_3 are distinct, S = {s_1,s_2,s_3,s_0}, or (beta) s_1 = s_2 = s, s_3
     different, S = {s, s_3, s', s''}.
     [If two of them exist and are equal and the third is missing: (beta). If at most one or two distinct exist: (alpha).]
     Use V >= 0 symmetric, supported on D-edges, ||V|| <= 1: tr|Y_X| >= |tr(VY)| = (3/4) sum_ab V_ab sqrt(c_a c_b), which is
     concave in c on {c_a = 1/9 - delta_a, delta >= 0, sum delta = 1/9}, a simplex with vertices 'one c_v = 0, the others
     1/9'. So tr|Y_X| >= (1/12) min_v (sum V - 2 r_v), r_v = row sums.
     (alpha) V = x on s_k - (T - P_k), y on s_0 - T, y = 2x/3, x^2 = 3/32: ||V||^2 = 8x^2 + 6y^2 = 1; sum V = 32x, r_{s_k} =
       r_{s_0} = 4x, r_a = 8x/3; bound 24x/12 = sqrt(3/8) = 0.6124 > 7/12.
     (beta) V = 29/50 on s - P_3, 3/10 on s_3 - (P_1 + P_2), 1/5 on s', s'' - T. ||V||^2 = top eigenvalue of
       [[2g^2 + 4b^2, 4 sqrt2 b^2],[4 sqrt2 b^2, 4a^2 + 8b^2]] (g = 29/50, a = 3/10, b = 1/5) <= 1, because (1 - 0.8328)(1 - 0.68)
       = 0.053504 >= 32 b^4 = 0.0512. sum V = 9.52, max r_v = 1.2: bound 7.12/12 = 0.5933 > 7/12.  QED
RK2-TAIL3 (computer-assisted, bb_tail.py + bb_hard.log). A_R, B_R 2-dim, C_R any dim, Re tr(P_A P_B P_C) = -1/8. Then the three
numbers D_AB, D_AC, D_BC (sum over two cosines of |kappa^2 - 1/4|; computed on the 2-dim side) are not all >= 7/12.
RK2-DEG3. In a positive realization of (10,10,x), x in {10,11,12}, a 10-event context A with r = 2 and n_t = 7 forces an event
with >= 4 neighbours in another context. Proof: else RK2-DEG+ for (A,B), (A,C), (B,C) gives tr|Y| > 7/12 for all three; seven
of the nine cosines of each pair are 1/2 (the common trine planes), so tr|Y_XY| = D_XY on the tails; the tail triple
constraint is entry 2(c); contradiction with RK2-TAIL3.

### entry 9 (18:59 UTC) checks of entry 8
* check_degplus.py: 1400 (random connected support with degrees <= 3, deficit vector) cases, |X| in {10,11,12}, including
  near-extreme deficits: def >= 2/9 never occurs outside the (4,6) structure (min bound 0.6667); LP value of max sum W equals
  1 - def to 2.2e-16 (120 cases). Planted (4,6) structures (alpha), (beta), (alpha with a missing s_k): supported on D_X,
  norms 1.000000, 0.997609, 1.000000, bounds 0.61237, 0.59333, 0.61237, as claimed.
* check_tail3.py: inequality (*) with true sign operators on 60 random tails x 6 multipliers: slack >= 0.0060;
  parametrisation vs direct 3.4e-14; box bound >= pointwise dual value on 4000 random boxes x 6 points (min gap 5.7e-5);
  best true value of D_AC + D_BC with D_AB >= 7/12: 1.0650 (< 1.1657).
* bb_tail.py: all three sign types closed; 487750 + 248 + 42 boxes, 8 s.
* opt_nt.py (NUMERICAL, local optimisation, no proof): for n_t = 6 and 5 the max-min of the three trace norms stays at
  0.5236 (k = 2) / 0.5269 (k = 3), attained at P_L phat = 0, i.e. at the n_t = 7 boundary. So RK2-DEG3 should extend to all
  of r = 2; not proved (the sign operators live in dimension 3 or 4 there).

### entry 10 (19:03 UTC) negative control for bb_tail; RK2-TAIL2 (COMPUTER-ASSISTED); RK2-D5 (PROVED)
* bb_control.py: with target 1.05 (below the value 1.0650 reached by true tails) the search does NOT close (404001 open boxes at
  the time limit); with target 1.10 it closes (1652813 boxes, 28 s). So D_AB >= 7/12 gives D_AC + D_BC <= 1.10 whenever neither
  sign operator is -1 (the reflection-reflection type was run at 1.10; the two easy types only at 1.1657).
* RK2-TAIL2 (bb_two.py, 3 parameters). For the tails: D_AB >= 3/4 => D_AC, D_BC <= 0.58; D_AB >= 2/3 => <= 0.70;
  D_AB >= 7/12 => <= 0.75. Boxes 4663 / 2391 / 6728, below 1 s each. Negative control (3/4 => 0.54, true frontier about
  0.56): not certified, as it must be.
* RK2-D5 (PROVED). If every event a of A has sum_{x in N_X(a)} (|N_A(x)| - 1) <= 4 (for example |N_X(a)| <= 2 and
  |N_A(x)| <= 3), then tr|Y_X| >= 3/4. Proof: every D_X-degree is >= 5. For a nonempty D-independent I, j = |N_D(I)| >= 5, and I
  avoids N_D(I), so i <= 5. If i <= j - 1 then c(I) <= i/9 <= (j-1)/9 <= c(N_D(I)). If i = j = 5 then A = I + N_D(I) and every a
  in I has all of N_D(I) as D-neighbours, so no X-event meets both parts and the A-X support is disconnected, against
  Prop 3.82(a). So def = 0 and (DUAL) gives 3/4.  QED
  Consequence with RK2-TAIL2 (0.58 < 7/12) and RK2-DEG+: r = 2, n_t = 7, and one pair as in RK2-D5 => BOTH other pairs contain
  an event with >= 4 neighbours in the other context.

### entry 11 (19:09 UTC) CORRECTION to entry 10; n_t in {5,6}; checks of RK2-56 and RK2-POLAR
* CORRECTION. The last sentence of entry 10 ('one pair as in RK2-D5 => BOTH other pairs contain an event with >= 4
  neighbours') is too strong for x in {11,12}. RK2-TAIL2 is proved for a GIVEN pair (A,B) with both tails 2-dimensional. For
  dim C_R = 3 the numerics (opt_56sum.py) show a tail with D_AC = 0.7632 >= 3/4 and D_BC = 0.5833 >= 7/12, so a pair (A,C) with
  D_AC >= 3/4 says nothing about (B,C). Correct statement (RK2-D5C): r = 2, n_t = 7.
    (i) x = 10: if some pair satisfies RK2-D5 (in one direction), both other pairs contain an event with >= 4 neighbours.
    (ii) x in {11,12}: same if that pair is (A,B); if it is (A,C) with base A, or (B,C) with base B, then (A,B) contains an
        event with >= 4 neighbours (uses D_AB >= 7/12 => D_AC, D_BC <= 0.745 < 3/4, bb_two.run(7/12, .745)).
* check_56.py: 24 complex synthetic models with r = 2, n_t = 6 and 5 (dim C_R - 1 or - 2 = 2, 3, 4): rank 2, U of dim 7,
  multiplicity of 1/2 in (B',C') >= 7, all identities (triple, kernel, ||Pi_A phat_w||^2 = (16/3)||kappa^* w||^2,
  Y_B + Y_C = P_L E P_L, slack identity, polar identity) with errors <= 2.6e-15; (3/4) sum_w ||Pi_A phat_w||^2 <= sigma_BC (min
  slack 0.034).
* opt_56sum.py (NUMERICAL, local optimisation): max of D_AB + D_AC under D_BC >= 7/12: n_t = 7: 1.0650 (k = 2), 1.0673 (k = 3);
  n_t = 6: 1.0705, 1.0673; n_t = 5: 1.0705, 1.0705. So for n_t = 5, 6 the maximum is slightly LARGER than for n_t = 7 (reached at
  small ||P_L phat||^2 = 0.015, not on the n_t = 7 boundary), but far below 7/6 = 1.1667. (The first run of this script
  printed None because the repeat count was overwritten by the imported source; fixed.)

### entry 12 (19:13 UTC) deficiency form without degree hypotheses; RK2-TAILSUM; RK2-POLAR; RK2-56 (proofs)
* RK2-TAILSUM (COMPUTER-ASSISTED, bb_sum.py). For the tails: D_AB + D_AC + D_BC <= 1.90. All six sign types: (p,p), (p,m), (m,m),
  (p,r), (m,r) closed already at 1.83 (bb_sum183.log), (r,r) closed at 1.90 (3787572 boxes, 76 s, bb_sum_rr190.log) and at 1.95
  (1654432 boxes, 30 s, bb_sum_rr195.log). (An earlier run of (r,r) at 1.90 stopped at its 60 s limit with 154150 boxes open;
  that was only the time limit.) Numerically the sup is 7/4.
* Rounding. Largest multiplier used in bb_tail.py: 249.7, so ||M|| <= 501.4; a pessimistic eigenvalue error 1e3*eps*||M||*4 =
  4.4e-10 against the margin 1e-3. (Double precision with a margin, not interval arithmetic.)
* RK2-DEF (from DUAL + TAIL3 + TAILSUM + TAIL2). Positive realization of (10,10,x), x in {10,11,12}, with seven common trine
  planes (r arbitrary). For a pair (W,X), |W| = 10, let def(W,X) = max over D_X-independent I subset W of c(I) - c(N_D(I)).
  Then (i) def > 2/9 for at least one of (A,B), (A,C), (B,C) (for (A,B): in both directions); so W contains I, D_X-independent,
  with |I| >= |N_D(I)| + 2, |N_D(I)| <= 4, and every a in I shares X-neighbours with at least 5 other events of W;
  (ii) def(A,B) + def(A,C) + def(B,C) >= 7/15 = 0.4667; (iii) if def(A,B) = 0 then def(A,C), def(B,C) > 0.226. [(ii) improved to 0.52 in entry 14]
  Proof. (3/4)(1 - def) <= tr|Y_X| = D on the tails. (i) not all D >= 7/12, so some (3/4)(1 - def) < 7/12, def > 2/9;
  c(I) - c(N) <= (|I| - |N|)/9 + delta(N) <= (|I| - |N| + 1)/9 gives |I| - |N| > 1; |I| + |N| <= 10. For a in I the events outside
  N_D(I) + a are not D-neighbours: at least 9 - 4 = 5. D_AB is symmetric in (A,B). (ii) 3 - (4/3) 1.90 = 7/15.
  (iii) D_AB >= 3/4 gives D <= 0.58 for the others, def >= 1 - (4/3) 0.58 = 0.22666...
* RK2-POLAR (PROVED). Pair (A,X), |A| = 10, S_A cap S_X = C psi, seven of the nine cosines 1/2, the other two kappa_8, kappa_9 != 1/2
  with unit principal vectors e_8, e_9 in A'. h_j = kappa_j^2 - 1/4, H = diag(h_8,h_9), rho_a = (<e_8|g_a>, <e_9|g_a>)/s_a in C^2.
  (0) rho_a^* H rho_b = -3/4 on D_X-edges. (i) If rho_a != rho_a', all common D_X-neighbours of a, a' have the same rho: the
  quotient of D_X by 'equal rho' has no 4-cycle. (ii) No class K != A of equal rho has rho_K^* H rho_b = -3/4 for all b outside K; in
  particular no class is D_X-complete to its complement.
  Proof. (0) Y_X = sum h_j |e_j><e_j| and <g_a|Y_X|g_b> = -(3/4)s_a s_b on D_X-edges. (i) (rho_a - rho_a')^* H rho_b = 0 puts rho_b on
  one line C v through 0 (H invertible), and rho_a^* H rho_b = -3/4 fixes the multiple of v. (ii) Z_ab := rho_a^* H rho_b,
  sum_b Z_ab c_b = 0 (Y_X psi = 0). For a in K: z_K c(K) = (3/4)(1 - c(K)), z_K = rho_K^* H rho_K. With x = 1_K - c(K):
  (Y_X (s x))_a = s_a sum_{b in K} Z_ab c_b = (3/4) s_a (1 - c(K)) for a in K, and -(3/4) s_a c(K) for a outside K: eigenvalue 3/4 of
  Y_X on a nonzero vector orthogonal to psi, so a cosine is 1, against S_A cap S_X = C psi.  QED
* RK2-56 (PROVED). Positive realization of (10,10,x), x in {10,11,12}, r_A = 2 (any n_t; U = ker E cap A', dim U = 7, B, C the others).
  (a) (B',C') has cosine 1/2 with multiplicity >= 7; let kappa_8, kappa_9 be the other two, D_BC = |kappa_8^2-1/4| + |kappa_9^2-1/4|.
  (b) Y_B + Y_C = P_L E P_L on S_A, P_U Y_B P_U = 0, kappa := P_U Pi_B P_L = -P_U Pi_C P_L has rank 7 - n_t <= 2, and
      ||Pi_A phat_u||^2 = (16/3)||kappa^* u||^2 (phat_u = p_u/||p_u||, u in U unit).
  (c) 4 ||kappa||_HS^2 = (3/4) sum_{u in ONB of U} ||Pi_A phat_u||^2 <= sigma_BC = 1/4 - (kappa_8 - 1/2)^2 - (kappa_9 - 1/2)^2.
  (d) If all B-C degrees are <= 3, then D_BC > 7/12, sigma_BC < 0.139, so ||kappa||_HS^2 < 0.035 and sum_u ||Pi_A phat_u||^2 < 0.186: the
      two or one non-common near-trine planes are close to common ones.
  Proof. (a) RK2-HALF with X = A. (b) Pi_B u = u/4 + p_u/2, Pi_C u = u/4 - p_u/2 (3.74(b)), <u'|p_u> = 0; Eu = 0 gives P_U(Pi_B + Pi_C)P_L = 0
  and Pi_A E Pi_A = P_L E P_L = Y_B + Y_C [Pi_A E Pi_A = Pi_A(Pi_B + Pi_C)Pi_A - Pi_A/2 - (3/2)P]. Pi_A p_u in L and <l|p_u> = <l|(Pi_B - Pi_C)u> =
  2<l|kappa^* u>, ||p_u||^2 = 3/4. The rank statement: N_u is a common trine plane iff Pi_A p_u = 0 iff kappa^* u = 0 (3.74(c)).
  (c) Theorem 3.53(a) for (B,C) with third context A: on the seven blocks span(u, phat_u), m_j = u (Pi_A u = u: no contribution) and
  p_j = phat_u contributes (1/2)(3/2)||Pi_A phat_u||^2; all other terms are >= 0; sigma from Corollary 3.62. (d) RK2-DEG+ (base B); maximise
  sigma under D_BC >= 7/12: if kappa_8 = 1/2 - a, kappa_9 = 1/2 + b (a, b >= 0), q^2 := a^2 + b^2, then 7/12 <= kappa_9^2 - kappa_8^2 = (a - 2a^2) + b + q^2
  <= 1/8 + q + q^2 forces q^2 > 0.1114 (at q^2 = 0.1114 the right side is 0.5702) [grid value of the minimum: 0.1382; the first draft
  of this line said 0.19, which was wrong]; both >= 1/2: kappa_8^2 + kappa_9^2
  >= 13/12, minimum of the square sum at equality kappa = sqrt(13/24): 19/12 - 2 sqrt(13/24) = 0.1114, sigma <= 0.1387; both <= 1/2:
  D <= 1/2 impossible.  QED

### entry 13 (19:15 UTC) check of DUAL on the test realizations
check_dual.py (with check_degplus_def.py): all 114 ordered pairs (W,X) of contexts with |W| <= 22 and positive probabilities of the
base, extra and split test realizations; the bound is non-trivial (> 0) in 80 of them; tr|Y_X| >= (3/4) max sum W holds in all, and is
an EQUALITY for H33 (9,12,12), W of 12 events, X of 9 events (0.75 = 0.75); LP value = 1 - def to 3.0e-15 (|W| <= 14).

### FINAL REPORT (written 19:14 UTC, corrected 19:18-19:19 UTC after entry 14)
PROVED (full proofs above): RK2-ID (entry 2), RK2-HALF and RK2-RED (entry 3), DUAL/MB (entries 4, 6), RK2-DEG+ (entry 8), RK2-D5 (entry
10), RK2-POLAR and RK2-56 (entry 12).
COMPUTER-ASSISTED (branch and bound in <= 5 real parameters, double precision; the thresholds used in the proofs have margins 1e-3 (TAIL3), 3e-3 and 5e-3
(TAIL2) against rounding below 1e-9; the TAILSUM bound 1.86 is meant up to that rounding):
RK2-TAIL3, RK2-TAIL2, RK2-TAILSUM; and, using them, RK2-DEG3, RK2-D5C, RK2-DEF.
MAIN RESULT. r = 2 with n_t = 7 in (10,10,x), x in {10,11,12}, is NOT excluded, but it forces an event with at least four neighbours in
another context (RK2-DEG3); more precisely one of the pairs (A,B), (A,C), (B,C) has a weighted Hall deficiency > 2/9 (RK2-DEF).
The same holds for r = 1 with n_t = 7 (only the seven common trine planes are used).
OPEN: (1) r = 2, n_t = 7 with a cross-degree >= 4 (this contains the rank-one seven-plane case r_B = 1 and the case ker E cap C_R != 0 of
RK2-RED); (2) r = 2 with n_t in {5, 6}: only RK2-56 is proved. RK2-DEG+ holds there too, so 'all degrees <= 3' would be excluded by the
tail statement 'the three trace norms are not all >= 7/12' for tails with near-trine planes; numerically their max-min is 0.5236-0.5269
(local optimisation, real models), but a direct branch and bound has about 8 (n_t = 6) or more parameters and was not done.
NUMERICAL: sup of D_AB + D_AC + D_BC = 7/4; max-min of the three = 0.5269 (n_t = 7); the n_t in {5,6} statement above.
DEAD ENDS: rank-two analogue of (T3) (forces T = 0 against tr T = -1/8); two pairs alone (max-min 0.66662 > 7/12); excluding one pair with
seven cosines 1/2 from D_X data alone (heuristic); triangle-inequality estimates for the tail lemma (1.15-1.57); signs of rows and columns
stay indefinite, as in rank one; first-order perturbation from n_t = 7 to n_t in {5,6} (error terms up to 0.7 against a margin of 0.07).

### entry 14 (19:18 UTC) CORRECTIONS (sign type -1; negative control) and sharper TAILSUM
* The value D_AC + D_BC = 1.0650 of entries 7, 9, 10, 11 (true tails with D_AB >= 7/12) is attained with W_B = -1 (both eigenvalues of
  P_B P_C P_B - 1/4 negative, D_BC = 0.355): check_opt_tail.py. This sign type is NOT covered by bb_tail.py (nor needed: it has
  D_BC <= 1/2 < 7/12). So: (a) the inequality 'D_AB >= 7/12 => D_AC + D_BC <= 1.10 (resp. 1.1657)' is proved only when neither sign
  operator is -1; RK2-TAIL3 as stated ('not all three >= 7/12') is unaffected. (b) My correction in entry 7 was itself misleading:
  0.9975 is the best value found of the pointwise dual for the reflection-reflection type and does not conflict with 1.0650.
  (c) The 'negative control' of entry 10 (bb_control.py, target 1.05) was NOT a valid control: 1.05 is above the numerical maximum
  0.9975 of that type, the run only hit its time limit. Valid control: bb_control2.py, a small box around p* = (0.162, 0.781, pi, pi,
  0.195) with pointwise dual value 0.96972: for the target 0.9647 the boxes containing p* are never certified (4 open at depth 19),
  for the target 0.9997 none of the open boxes contains p*. The negative control of bb_two.py (3/4 => 0.54) is valid only as far as the
  grid value 0.56 of phi_two.py (attained by true tails) shows that 0.54 is false; it is.
  (d) The same remark applies to opt_56sum.py: its maxima 1.0650-1.0705 have one of the two numbers below 1/2. The relevant quantity for
  'all degrees <= 3' is the max-min of the three trace norms (opt_nt.py): 0.5236-0.5269 for n_t = 7, 6, 5, against 7/12 = 0.5833.
* RK2-TAILSUM improved: (r,r) closed at 1.86 (10013435 boxes, 229 s, bb_sum_rr186.log); the other five types closed at 1.83. So
  D_AB + D_AC + D_BC <= 1.86 and RK2-DEF (ii) becomes def(A,B) + def(A,C) + def(B,C) >= 3 - (4/3) 1.86 = 0.52.
* Not decided: RK2-TAIL3 with the threshold 0.55 instead of 7/12 (bb_tau055.log): the two easy types closed, (r,r) hit its 75 s limit
  with 646892 open boxes. Not claimed.
* Clock: the times in the headings of entries 7-14 were typed by hand. Real write times from `date`: entry 7 before 18:52:53, entry 8 18:55:19,
  entry 9 18:59:40, entry 10 19:04:19, entry 11 19:08:19, entry 12 19:12:50, entry 13 and the final report 19:14:00, entry 14 19:17:26.
