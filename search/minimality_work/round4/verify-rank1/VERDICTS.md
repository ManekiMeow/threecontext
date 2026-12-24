# Referee report: round 4, direction rank1 (rank-one Omega on a 10-event context)

Referee started 11:42 UTC; deadline 13:40 UTC. Inputs read: CONTEXT2-4.md, exclusions/13-pair-reduction.md
(Thm 3.53, Cor 3.56, Thm 3.60, Cor 3.62, Lemma 3.63, Prop 3.67, Lemma 3.68 = Lemma T, Lemma 3.69, Thm 3.70-3.71),
round4/rank1/NOTES.md (entries 0-8 + both final reports) and the attack agent's structured result.
Scripts of the attack agent rerun (check_rank1.py, check_gp8.py, synth7.py): outputs as claimed.

Method: every step re-derived by hand (notes below); independent check script verify_rank1.py in this folder
(own code; general-size contexts, all 22 rlz.py realizations, splits/blow-ups, synthetic seven-plane configurations
with random complex frames and |Y|, |Z| in {10, 11, 12}).

## Verdicts (appended as reached)

### R3-F6 -- CORRECT (11:49)
Re-derived (i)-(iii). (i): for u in A', Eu = (Pi_Y + Pi_Z - 1/2)u; the two projector identities
(P1+P2-1)^2 + (P1-P2)^2 = 1 and anticommutation of P1+P2-1 with P1-P2 checked by expansion; eigenvalues 1/2 (U),
3/2 (p_u), 2 (psi) of Pi_Y + Pi_Z give p_u perp U, psi; Pi_Y u = u/4 + p_u/2, Pi_Y p_u = (3/4)p_u + (3/8)u, the 2x2
matrices are the projectors onto (1/2, +-sqrt3/2). (ii): dim U = 9 - r because ker(E|S_A) = C psi + (ker E cap A');
Pi_A p_u lies in L (dim r), so U0 = kernel of a linear map U -> L; orthogonality of T_u, T_u' from
<p_u|p_u'> = (3/4)<u|u'>. (iii): via R3-TRINE; the A-line u of a trine plane T lies in U, p_u in T and perp u, so
Pi_A p_u = 0. Also: any family of mutually orthogonal common trine planes has orthonormal A-lines in U0, so n_t is the
maximal number of such planes. No gap.

### R3-TRINE -- CORRECT (11:49)
P_T commutes with the Pi_k, so P_T psi lies in S_A cap S_Y cap T = 0 (distinct lines). Bloch vectors with
n_i.n_j = 2|<e_i|e_j>|^2 - 1 = -1/2 sum to 0, so the three projectors sum to 3/2 on T and E = 0 there (P = 0 on T).
Eight orthogonal planes: A' = (8 orthonormal A-lines) + Cl, E = 0 on psi and the 8 lines, rank <= 1; rank 0 is
excluded by tr Omega = sum_a u_a = 1, which uses |A| = 10 (implicit in the setting). No gap.

### RK1-TRIPLE -- CORRECT (11:50)
tr(Pi_A Pi_Y Pi_Z) = sum_a <Pi_Y g_a|Pi_Z g_a> = 0 (spans of N_Y(a), N_Z(a) orthogonal by triangle-freeness); in the ONB
psi + ONB(U) + ONB(L): 1 + (9 - r)(-1/8) + tr(P_L Pi_Y Pi_Z) = 0. Independent cross-check found by the referee:
for l_i in L, E l_i = (Pi_Y + Pi_Z - 1/2) l_i, so ||E l_i||^2 = 1/4 + 2 Re<l_i|Pi_Y Pi_Z|l_i>, and
tr Omega = 4 sum_i ||E l_i||^2 = r + 8 Re tr(P_L Pi_Y Pi_Z); with tr Omega = 1 this is again (1 - r)/8. (For r = 1 this
also shows ||h||^2 = 1/4 <=> <l|Pi_Y Pi_Z|l> = 0.) nu_Y + nu_Z <= 1: Bessel with the orthonormal yhat, zhat, or directly
|<l|El>| <= ||El|| = 1/2; equality iff l = Pi_Y l + Pi_Z l iff El = l/2. No gap.

### Numerical part 1 (11:52): verify_rank1.py, log verify_rank1.log (own code, all 22 rlz.py realizations)
* Part A, EVERY context of every realization (sizes 9..30, ranks 0..29): R3-F6(i) (Pi_Y+Pi_Z)u = u/2,
  <p_u|p_u'> = (3/4)<u|u'>, p_u perp U and psi, <u'|Pi_X|u> = <u'|u>/4, Pi_Y p_u = (3/4)p_u + (3/8)u, Pi_Z p_u =
  (3/4)p_u - (3/8)u: <= 3.8e-15. Generalized triple identity for an n-event context, tr(P_L Pi_Y Pi_Z) = (n-9-r)/8
  (the n = 10 case is RK1-TRIPLE): <= 8.9e-16. tr Omega = r + 8 Re tr(P_L Pi_Y Pi_Z) = sum_A u: <= 2.6e-14. Bounds
  (n-1) - 2r <= n_t <= n-1-r hold everywhere; the planes T_k built from U0 reduce all three projectors, are
  mutually orthogonal, carry three lines with |overlap|^2 = 1/4, and E T_k = 0: <= 7.7e-15. (Every context with
  U != 0 in the test set has n_t = 8, also the 12- and 13-event contexts.)
* Part B, the 7 rank-one 10-contexts, both X (14 cases): (T1), ||h||^2 = 1/4, |lam|^2 = u, <l|Pi_Y Pi_Z|l> = 0,
  <l|El> = nu_Y + nu_Z - 1/2, RK1-ID (a) [kappa/2, Gram matrix, v2 = v1 + w, Pi_A v2 = nu l + kappa, w perp v1,
  ||v2||^2 = nu + ||w||^2], (b) edge, (c) row, (d) column, (e) both reality statements: all <= 5.7e-15.
  nu_Y + nu_Z = 1 in the blow-ups and degenerate ones, = 0 in the point split (10,12,12) (consistent: only the
  blow-ups were claimed to be equality cases). LIMITATION confirmed: kappa = 0 and w = 0 in all 14 cases, and the
  event-level Gram statement (f) is VACUOUS on the test set (no pair of A-events without a common X-neighbour);
  (f) is however literally an entry of the matrix identity (a), which is tested (5.7e-15).
* Part C, RK1-SPLIT: for every 10-context of every realization (rank 1 and rank 9), a split of a random event of
  each other context (complex coefficient) and a complex Y-Z edge blow-up: A's vectors, E|S_A, U and U0 unchanged
  (as subspaces) to <= 5.2e-15; dimensions 8 -> 8 (rank one) and 0 -> 0 (rank 9).

### RK1-ID -- CORRECT (11:52)
Every step re-derived. (a): for u in U, <u|Pi_X l> = <Pi_X u|l> = +-<p_u|l>/2 and <u|(Pi_X - Pi_W)l> = +-<p_u|l>;
block decomposition of Pi_A Pi_X Pi_A over C psi + U + C l (psi row/column trivial since Pi_X psi = psi and l, U perp
psi). Pi_Z Pi_Y u = -u/8 + p_u/4 recomputed (uses Pi_Z p_u = (3/4)p_u - (3/8)u), so <u|v2> = <p_u|l> = <u|kappa_Y>;
<l|v2> = nu_X by RK1-TRIPLE; <psi|v2> = 2<E psi|l> = 0. (b): edge formula from F = 3/2 + (3/2)P + E and
<g_a|Pi_W|g_x> = 0. (c): the two expansions in the basis of X, multiply by lam_a, and
lam_a conj(T_a) = conj(s_a - 3 s_a f_X(a)) = s_a(1 - 3f_X(a)) (s_a real). (d): same with psi, l expanded in A and
<g_x|l> = <g_x|v1>. (e): the right-hand sides of (c), (d) are real, and <v2|g_x><g_x|v1> = |<v1|g_x>|^2 +
<w|g_x><g_x|v1>. (f): (a,a') entry of (a) with <g_a|P_U|g_a'> = -s_a s_a' - conj(lam_a) lam_a'. Positivity is not
used anywhere in (a)-(f). No gap. (Numerics: Part B above; kappa != 0 instances exist only synthetically, Part D.)

### RK1-CHAR -- FIXABLE GAP (11:53)
Correct: n_t = 8 <=> kappa_Y = 0 <=> kappa_Z = 0 <=> l eigenvector of Pi_A Pi_Y Pi_A; the n_t = 7 statements
(kappa_Y = <p_m|l> m, k_Y != 0; 2x2 block, det(block - 1/4) = -|k_Y|^2/4 != 0, so exactly seven cosines equal 1/2).
(The 2x2 matrix in the basis (l, m) is the transpose of the stated one: entry (l,m) is conj(k_Y)/2; same spectrum.)
GAP: "n_t = 8 <=> 1/2 is a principal cosine of (A', Y') of multiplicity 8". With kappa = 0 the spectrum of
P_A' Pi_Y P_A' is 1/4 (x8) and nu_Y, so the multiplicity of the cosine 1/2 is 9 when nu_Y = 1/4. Nothing excludes
nu_Y = 1/4 (in the open eight-plane case RK1-8 only gives 0 < nu_Y < 1; GP8's proof shows nu = 1/4 only forces D_X
to have no edges). So "=>" is unproved as stated.
FIX / corrected statement: n_t = 8 <=> kappa_Y = 0 <=> kappa_Z = 0 <=> l is an eigenvector of Pi_A Pi_Y Pi_A <=> 1/2 is
a principal cosine of (A', Y') of multiplicity AT LEAST 8 (exactly 8 unless nu_Y = 1/4, when it is 9). For n_t = 7
the multiplicity is exactly 7. (Nothing downstream uses "exactly 8".)

### R3-NT -- CORRECT (11:53)
Chain re-derived: eight orthogonal common trine planes => rank one (R3-TRINE) and n_t = 8 (R3-F6(iii) gives eight
orthonormal lines in U0, R3-F6(ii) n_t <= 8) => kappa = 0 (RK1-CHAR). R reduces all Pi_k; S_B = C psi + 8 B-lines
+ (S_B cap R) gives B_R = Cb; Pi_B l = b<b|l> because R is Pi_B-invariant. nu_B > 0 is needed (if nu_B = 0 the triple
identity says nothing about <b|Pi_C l>) and is correctly obtained from Cor 3.62 (l would be an A-sector; Cor 3.62:
nine blocks, no A-sector). Then conj(<b|l>)<b|Pi_C l> = <Pi_B l|Pi_C l> = 0 gives w_B = 2b<b|Pi_C l> = 0 = (T3);
(T1) = rank one; (T2) = RK1-ID(a) with kappa = 0, P_U = Pi_A - P - ll*. Lemma 3.68 (all probabilities positive,
|A| = 10, |B| = 10 <= 11, third context of any size) gives nu_B = 1, l in S_A cap S_B, l perp psi: contradiction
with Cor 3.56(3) ((10,10,10), (10,10,11)) and with the last sentence of Cor 3.62 (two 10-contexts of (10,10,12)).
All cited results exist in exclusions/13 and say what is used. The block-language equivalence (eight blocks of (A,B)
with kappa_j = 1/2, m_j in S_C, p_j perp S_C <=> eight common trine planes) checked: the block plane is Pi_A-, Pi_B-
invariant (perp psi) and Pi_C acts as P_{m_j}; conversely the C-line of a trine plane is the unique line at 60 degrees
to u and v, i.e. along u - v when <u|v> = 1/2. Agrees with twoten THEOREM NT and Thm 3.71's d = 20 argument.

### RK1-8 -- CORRECT (11:53)
Re-derived (a)-(e). R = Cl + Y_R + Z_R when the events span C^d (P_R S_k = S_k cap R since R reduces Pi_k).
(a): an open partition in which the 10-context A has no 10-event partner is (10,11,11); otherwise R3-NT.
(b): kappa_X = 0 gives (T1), (T2) for both X; (T3) for X <=> w_X = 0; Lemma 3.68 with |X| = 11 and Cor 3.56(4)
exclude w_X = 0; nu_X > 0 by Cor 3.62 (A-sector), nu_X < 1 as l is not in S_X. (c): Pi_Y l, Pi_Y Pi_Z l in the 2-dim
Y_R, nonzero, orthogonal by the triple identity. (d): dim(Cl + Y_R + Z_R) in {3,4,5} (l not in Y_R), d = 17 + that;
P_{Y_R} l = Pi_Y l gives <yhat1|l> = sqrt(nu_Y), <yhat2|l> = 0; Pi_Y Pi_Z l = sqrt(nu_Z) tau_Y yhat2 (as
<yhat1|zhat1> = 0), so tau_Y != 0; the phases of yhat2 and zhat2 are independent, so tau_Y, tau_Z > 0 simultaneously.
(e): RK1-ID(e) with v1 = sqrt(nu_Y) yhat1, w_Y = 2 sqrt(nu_Z) tau_Y yhat2 (Z analogous with w_Z = 2 sqrt(nu_Y) tau_Z
zhat2). d = 20: dim R = 3, Y_R != Z_R (else Pi_Y Pi_Z l = Pi_Y l and nu_Y = <l|Pi_Y Pi_Z|l> = 0), so Y_R cap Z_R = Cq;
in Thm 3.70's coordinates B_T C_T l = x_1 e_1 + g z e_2, C_T B_T l = x_1 e_1 + g x_2 c and |x_1|^2 = -g conj(x_2) z, so
(b) <=> x_1 != 0 <=> (i-gen). The identification with (i-gen) is exact. No gap.

### GP8 -- CORRECT (11:53)
Re-derived: off-diagonal entry of (T2) on a D_X-edge gives (3/4)s_a s_a' + (nu - 1/4)conj(lam_a)lam_a' = 0; nu = 1/4
impossible (s > 0); r = lam/s, conj(r_a) r_a' = -K, K = 3/(4nu - 1); connected D_X on 10 vertices => all r_a != 0;
K < 0: one phase, contradicting sum c_a r_a = <l|psi> = 0; K > 0: real, alternating signs, bipartite, |r| = R / S on
the two sides with RS = K, R c_1 = S c_2, 1 = sum |lam|^2 = R^2 c_1 + S^2 c_2 = RS(c_1 + c_2) = RS, so nu = 1.
Equivalence (T2) <=> kappa_X = 0 for rank one: apply both sides to l. Corollary: in open partitions nu_X < 1
(S_A cap S_X = C psi, Cor 3.62), so D_Y and D_Z are disconnected in the eight-plane case (vacuous in (10,10,x) by
R3-NT). The remark that (T3) and |X| <= 11 enter Lemma 3.68 only through steps 2-5 (connectivity) is accurate
(step 6 of Lemma 3.68 uses only (T2), positivity and connectivity). Remark (no error): (T1) is not used either; the
proof needs only a unit l in S_A, l perp psi, (T2) with real nu, positivity and connectivity.
check_gp8.py rerun: all 14 cases have NO D_X-edge (GP8 vacuous on the test set, as the agent says).

### Numerical part 2 (11:55): verify_synth.py (log verify_synth.log), verify_char.py (log verify_char.log)
* 60 synthetic seven-plane configurations (NOT realizations): psi + 7 trine planes + N + tail R' of dim k with
  GENERIC COMPLEX Y', Z', l_perp ((|Y|,|Z|,k) in (10,10,2), (10,10,3), (10,11,3), (10,11,4), (10,12,5), (11,11,3),
  (11,11,5), (11,10,4), (12,12,7), (11,12,6)), the triple constraint (S2) imposed by a phase rotation of Z', random
  complex frame (the agent's synth7.py only uses real tails in a complex frame). Results: tr(ABC) = tr(ACB) = 0,
  rank E|S_A = 1, ||h||^2 = 1/4, dim U = 8, n_t = 7 in all 60; (S1) alpha = <phat|l>, Pi_Y/Pi_Z on N; (S2);
  RK1-ID(a) Gram and Pi_A v2 = nu l + kappa; kappa_Y = (sqrt3/2) alpha m = -kappa_Z; (S3) nu, v1, w for X = Y;
  (S4) seven cosines 1/2, kappa_8^2 + kappa_9^2 = nu + 1/4, kappa_8 kappa_9 = ||P_X' l_perp||/2, max cosine < 1,
  sigma >= 0 <=> criterion; for |B| = 10: rank E|S_B = 2, n_t(B) = 7, E b_N, E b', <b'|P_C' l_perp>, (3/4)alpha^2 <=
  kappa_9(1 - kappa_9) (alpha^2 <= 0.239 observed), (S7) v2^B, gamma = nu_B/beta, <l|e_C> = -gamma/2, (S8) as a
  subspace identity 4||Eg||^2 = |<v2|g>|^2 + (1 - gamma^2)|<b'|g>|^2 for random g in S_B, (S9) ||v2||^2 = gamma^2:
  all <= 3.2e-15, no boolean violation.
  SIGN ERROR FOUND: for X = Z the formula obtained from (S3) by the stated rule "y and z swapped",
  w_Z = (sqrt3/2) alpha z_N + 2 P_Z' P_Y' l_perp, is FALSE (error 0.43); the true formulas are
  v1^Z = -(sqrt3/2) alpha z_N + P_Z' l_perp and w_Z = -(sqrt3/2) alpha z_N + 2 P_Z' P_Y' l_perp (error 5.5e-16).
* Observations: sigma_AX >= 0 and gamma <= 1 hold automatically in every synthetic configuration (both follow from
  the subspace geometry and the triple identity: gamma = ||v2|| <= 2||h|| = 1 and ||h||^2 = 1/4 is equivalent to
  <l|Pi_Y Pi_Z|l> = 0). So (S4)'s criterion and (S9) carry no information beyond the configuration of subspaces.
  The (10,10,10) shape with k = 2 (d = 19) is realizable at the subspace level (consistent with RK1-SPLIT).
* verify_char.py: eight-plane configurations of RK1-8's generic (10,11,11) shape (psi + 8 trines + tail
  span(l, Y_R, Z_R), dim Y_R = dim Z_R = 2, triple identity, Pi_Y Pi_Z l != 0 != Pi_Z Pi_Y l, <zhat2|l> = 0) with
  nu_Y = 1/4: rank one, kappa = 0, n_t = 8, and the principal cosine 1/2 of (A', Y') has multiplicity 9 (8 for
  nu_Y = 0.4, 0.1). Confirms the RK1-CHAR gap at the subspace level (no realization known either way).

### RK1-7 -- FIXABLE GAP (11:56) (one sign error in a parenthetical; all conclusions stand)
Re-derived (S1)-(S10). (S1): m perp T_k (m perp U0, m perp p_u for u in U), so N subset R; l in R (l perp U and
<p_u|l> = 0 for u in U0); alpha = (2/sqrt3)<p_m|l> != 0 as m is not in U0; N reduces Pi_Y, Pi_Z, so
Y_R = C y_N + Y' with dim Y' = |Y| - 9; R = N + span(l_perp, Y', Z'). (S2): Pi_Y l = (sqrt3/2) alpha y_N + P_Y' l_perp,
Pi_Z l = -(sqrt3/2) alpha z_N + P_Z' l_perp, <y_N|z_N> = -1/2, triple identity. (S3): Pi_Y z_N = -y_N/2 gives w_Y;
y_N-component (sqrt3/2) alpha != 0, so w_Y != 0, (T3) fails; kappa_Y = <p_m|l> m. (S4): 2x2 block
[[nu, +-(sqrt3/4)alpha], [+-(sqrt3/4)alpha, 1/4]], det = ||P_X' l_perp||^2/4; sigma algebra checked. Remark: the two
cosines in R are < 1 in every partition (cosine 1 would need l_perp in X', but then <l_perp|P_Y'P_Z'|l_perp> =
||P_W' l_perp||^2 >= 0, against (S2)), so "two blocks in R" holds without Cor 3.62. (S5): substitution of
kappa_X = +-(sqrt3/2) alpha m into RK1-ID(c),(e),(f); frame identities sum zeta zeta* = I_2 (<l|m> = 0), sum s zeta = 0;
phase argument on connected D_X correct. (S6): E b_N = (sqrt3/2)alpha l (m = b_N + c_N), E b' = beta l + (P_C' - 1/2)b'
(Pi_A b' = <l|b'> l = beta l), ||(P_C' - 1/2)b'|| = 1/2 and perp N while l has N-component alpha phat, so rank
Omega_B = 2; n_t(B) = 7 from R3-F6 (>= 7 shared planes, <= 9 - 2); (B,C) blocks and Thm 3.53(a) for (B,C) with third
context A: <phat|Pi_A|phat> = alpha^2 (phat perp psi, U0, m), so (3/4)alpha^2 <= sigma_BC = kappa_9(1 - kappa_9) <= 1/4
(kappa_9 = ||P_C' b'|| in (0,1): nonzero by (S2), < 1 by S_B cap S_C = C psi). (S7)-(S9): v2^B, E g_b = rho l + y e_C,
<l|e_C> = -gamma/2, the completed square, ||v2||^2 = gamma^2 identically -- all recomputed. (S10): RK1-ID(d) with
<v2|g_b><g_b|v1> = phi_b conj(rho_b), rho = (phi + gamma y)/2; reality via RK1-ID(e) and alpha, gamma > 0.
GAP (statement only): in (S3) "likewise for Z with y and z swapped" gives the wrong sign of the N-terms (refuted
numerically, see Part 2). Corrected statement of (S3): nu_X = (3/4)alpha^2 + ||P_X' l_perp||^2;
v1^Y = (sqrt3/2) alpha y_N + P_Y' l_perp, w_Y = (sqrt3/2) alpha y_N + 2 P_Y' P_Z' l_perp;
v1^Z = -(sqrt3/2) alpha z_N + P_Z' l_perp, w_Z = -(sqrt3/2) alpha z_N + 2 P_Z' P_Y' l_perp (i.e. y <-> z AND
alpha -> -alpha). Nothing downstream depends on the sign ((T3) fails for Z because the z_N-component is nonzero;
(S6)-(S10) take B = Y, which is WLOG after replacing p by (Pi_Z - Pi_Y)m). Notation nit: in (S6) "Y' = C b'" means
the tail B' of B. (S8) and (S10) are not testable without events; they follow from Lemma 1.1 / RK1-ID(d) and the
subspace identities verified above.

### RK1-SPLIT -- CORRECT (11:57)
Split of u in Y: S_Y' = S_Y + Ce, F' = F + ee*, so E' = E + ee* (with E extended to C^{d+1} by its formula, i.e. -3/2 on
e; Lemma 3.63 writes E (+) (-1/2)); Y-Z blow-up (Prop 3.67): e in S_Y' cap S_Z', E' = E + 2ee* (E (+) 1/2). e perp S_A
and e perp U, so E'|S_A, U (= ker E cap A') and U0 (Pi_Y' u = Pi_Y u, Pi_Z' u = Pi_Z u) are unchanged. Partitions:
(10,10,10) -> (10,10,11) (d 20) -> (10,10,12) (d 21) by splits of a non-A context, (10,11,11) in d 20 by a Y-Z blow-up
(a Y-Z edge exists: s_y = sum_z <g_y|g_z> s_z != 0); positivity preserved. Eight-plane case not reachable: n_t is
invariant and is 7 in every (10,10,x) (RK1-8(a)). d = 19 claim: by (S2) <l_perp|b'><b'|c'><c'|l_perp> =
-(3/8)alpha^2 < 0, while three parallel vectors give |L|^2 >= 0, so dim span(l_perp, b', c') >= 2, and = 2 from
d = 17 + dim. (Minor omission: (S1)'s formula needs the events to span C^19; they do, since a realization of
(10,10,10) in its span has dimension >= 19 by n <= 2d - 7.) Numerics: Part C (splits and complex blow-ups of all
10-contexts) and Part 2 ((10,10,10) tail with k = 2 exists at the subspace level).

### RK1-CONJ -- UNVERIFIABLE (conjecture, not claimed proved) (11:57)
Its reduction statement is accurate: by R3-NT/RK1-8 the open cases are exactly the (10,11,11) eight-plane generic
tail (D_Y, D_Z disconnected by GP8) and the seven-plane normal form in all four partitions (contains the images of
d = 19 (10,10,10) rank-one contexts by RK1-SPLIT). The sanity remark (point blow-ups have rank-one 10-contexts with
eight planes, so context sizes or positivity must be used) is confirmed by Part B.

### Addendum to RK1-ID (11:57): general-rank row/column identities (verify_rowcol_general.py, log)
Referee's derivation, valid for every context A (any size, any rank), other context X, a in A, x in X:
  3c_a(1 - 3f_X(a)) = 2<g_a|Pi_X E|g_a> - 4 sum_{x in N_X(a)} |<g_x|E g_a>|^2   (right side real),
and the column formula is the same identity with the roles of the two contexts exchanged. For rank one,
2<g_a|Pi_X E g_a> = lam_a<g_a|v2> = nu|lam_a|^2 + lam_a<g_a|kappa_X>, 4|<g_x|E g_a>|^2 = |lam_a|^2|phi_x|^2 and
2<g_x|Pi_A E g_x> = <v2|g_x><g_x|v1> (Pi_A E = l h*), which gives exactly RK1-ID (c), (d), (e). Tested on all ordered
context pairs of all 22 realizations (ranks up to 29, so the analogues of the kappa- and w-terms are non-zero and
of size up to 1): errors <= 2.7e-15, imaginary parts <= 4.9e-17. This tests the mechanism of (c)-(e) beyond the
kappa = w = 0 instances.

### Extra checks (11:58)
* NOTES entry 8 (not a structured claim): the Lemma 1.1 form 1 - 9c_y = (1 - 4nu_Y)A_y^2 + B_y^2 + 4 sqrt(nu_Y) A_y Phi_y
  re-derived as 4||E t||^2 = ||t||^2 + 8 Re<t|Pi_A Pi_Z|t> = A^2 + B^2 + 8 sqrt(nu_Y nu_Z) tau_Y A B for the tail part t
  of g_y (identical after expanding Phi_y); the reduced column formula Phi_y(sqrt(nu_Y)A_y - U_y Phi_y) is RK1-ID(d)
  with v2 = sqrt(nu_Y) yhat1 + 2 sqrt(nu_Z) tau_Y yhat2 in Y_R (R reduces E). Consistent.
* Citation "d20 entry 10" in RK1-8 exists (round2/d20/NOTES.md entry 10) and says: x1 = 0 iff some pair has eight
  blocks; matches Thm 3.70 in exclusions/13.

## SUMMARY TABLE (11:58)

| claim | status claimed | verdict | note |
|---|---|---|---|
| R3-F6 | proved | correct | all of (i)-(iii) re-derived; numerics on every context of 22 realizations (<= 7.7e-15) |
| R3-TRINE | proved | correct | rank 0 excluded by tr Omega = 1 (|A| = 10, implicit) |
| RK1-TRIPLE | proved | correct | independent cross-check: tr Omega = r + 8 Re tr(P_L Pi_Y Pi_Z) |
| RK1-ID | proved | correct | (a)-(f) re-derived; general-rank row/column identity tested on all pairs (<= 2.7e-15); (f) vacuous on test set |
| RK1-CHAR | proved | fixable-gap | "multiplicity 8" must read "at least 8" (9 iff nu_Y = 1/4; subspace example built) |
| R3-NT | proved | correct | chain via R3-TRINE, R3-F6, Cor 3.62, triple identity, Lemma 3.68, Cor 3.56(3)/3.62 |
| RK1-8 | proved | correct | (a)-(e) re-derived; d = 20 identification with (i-gen) exact |
| GP8 | proved | correct | = step 6 of Lemma 3.68; (T1) not even needed; vacuous on the test set |
| RK1-7 | proved | fixable-gap | sign error in (S3) "likewise for Z with y and z swapped": the z_N-terms carry -(sqrt3/2) alpha; no downstream effect |
| RK1-SPLIT | proved | correct | split/blow-up invariance tested on all 10-contexts; d = 19 needs events spanning C^19 (automatic) |
| RK1-CONJ | conjecture | unverifiable | not claimed proved; its reduction statement is accurate |

No claim is wrong. Files: VERDICTS.md, verify_rank1.py (+ .log), verify_synth.py (+ .log), verify_char.py (+ .log),
verify_rowcol_general.py (+ .log), all in round4/verify-rank1/.

Referee finished 12:00 UTC (before the 13:40 deadline); the summary table above is final.
