# Round 3 referee report: claims D20-1 .. D20-9 (round-2 direction d20) and P1, M identity (round-2 dim19)

Referee: adversarial verification, every step re-derived. Running file; verdicts are appended as they are reached.
Sources: round2/workflow_output.json (result[2], direction d20), round2/d20/NOTES.md, round2/dim19/NOTES.md
(entries 2, 3), exclusions/13-pair-reduction.md, CONTEXT2.md, CONTEXT3.md.
Scripts of this referee: this folder (verify_*.py).

Order of work: D20-6, D20-7, D20-1, D20-3, D20-4, D20-5, then D20-2, D20-8, D20-9, P1, M identity.

## Log
* 2026-12-24 session 1 started; read CONTEXT2/3, exclusions/13, d20 claims and NOTES, dim19 NOTES.

### Side finding (test infrastructure, affects only complex test realizations)
`search/pair_intersection.py`, class `Real`: the rephasing line multiplies g_x by conj(<g_x|psi>/|<g_x|psi>|), which
makes <g_x|psi> = <g_x|psi>^2/|.| -- real only for real realizations. All repository test realizations are real, so no
repository check is affected; for complex test realizations the correct factor is <g_x|psi>/|<g_x|psi>|.
(Confirmed: on a complex-coefficient blow-up, max |Im <g|psi>| = 0.28 after the repository rephasing.) My `rlz.py`
applies the correct rephasing (`fix_phases`).

Test realizations used by this referee (`rlz.py`, all checked: contexts orthonormal, psi in every span, no triangles,
errors <= 3e-15): H33; the three repository blow-ups; certified (10,11,29), (11,11,16), (11,11,14); and new ones:
double point-C blow-up (11,12,14) d=22; point-C + point-B blow-up (11,13,13) d=22; a complex-coefficient point-C
blow-up (10,12,13); three degenerate realizations with a probability-0 event (split a line/point of H33 with a new
direction e and add e to another context: (9,13,13), (10,12,13), (10,13,12)); blow-ups of the certified (10,11,29) and
(11,11,16) ((10,12,30), (11,12,29), (11,12,17), (12,12,16)).

## D20-6 (Lemma P, exact pairs) -- VERDICT: correct

Checked line by line.
(1) For an X-Z edge, triangle-freeness gives <x|Pi_Y|z> = 0, so 2G_xz = <x|F|z> = (3/2)G_xz + (3/2)s_x s_z +
<x|E|z>, i.e. G_xz = 3 s_x s_z + 2<x|E|z>, and <x|E|z> = <x|Pi_X E Pi_Z|z> = 0. Symmetry: (Pi_Z E Pi_X)^* = Pi_X E Pi_Z.
(Robust form: holds for every pair with no common Y-neighbour; for graph edges carrying a zero overlap it forces
s_x s_z = 0, so zero-probability events have no Z-overlaps at all.)
(2) psi = sum_z s_z g_z gives s_x = 3 s_x f_Z(x); divide by s_x > 0. Same for z in Z+.
(3) sum_z c_z |N_{X+}(z)| = sum_{x in X+} f_Z(x) = |X+|/3 (pure double count). For z in Z+, 1/3 = f_X(z) =
sum_{x in N_{X+}(z)} c_x <= |N_{X+}(z)|/9, equality iff all are rigid.
(4) sum_z c_z = 1, so the c-weighted mean of |N_{X+}(z)| over Z+ is |X+|/3 <= 11/3 < 4: some z in Z+ has exactly 3
X+-neighbours, all rigid. Theorem 3.1 (exclusions/01; its counts are counts of POSITIVE events: classes of mass
1/12, 1/4, 1/4, 5/12, resp. t, 1/12-t, 1/6+t, 1/4-t, each event <= 1/9; re-derived, min 12 for all t in [0,1/12])
gives >= 12 positive events in Y and in Z.
One-sided version: the double count becomes <= |X+|/3 and the degree bound needs only f_X(z) >= 1/3: correct.
Consequence (<= 32 positive events): Lemma 1.1 + Theorem 1.2 give every context >= 10 positive events, so every pair
has a side with <= 11 positive events, and Lemma P would give >= 10 + 12 + 12 = 34 positive events. Correct.
Instances: equality case of Theorem 3.53 (see D20-7); Lemma 3.54 needs only (H)(ii) (= Pi_W E Pi_A = 0) for
|W+| >= 12 (and also |V+| >= 12); Theorem 1.8: in an extremal realization E = Q/2 and E g = Q_AC g/2 for g in S_C
(Q_BC = 0), Q_AC perp S_B, so (C,B) is exact and |B+|, |A+| >= 12. All correct.
Numerics (`verify_P.py`, log `verify_P.log`): exact pairs (||Pi_Z E Pi_X|| <= 6e-15) occur in H33 (9,12)x2, all
point blow-ups (10,12), B-C blow-up (9,13)x2, the new double blow-up (11,12) [X = 11 events: 7 rigid, other contexts
12 and 14], the complex blow-up and the three degenerate realizations (incl. a probability-0 event inside the exact
pair). In every one: edge formula exact (<= 1.7e-15), all masses 1/3 (<= 1.8e-15), double count = |X+|/3 (<= 1.1e-14),
min degree >= 3 with every degree-3 event having three rigid neighbours, and all Lemma P(4) predictions true (20/20).
Robust edge formula G = 3ss + 2<E> holds on every edge of all 17 realizations (<= 3.9e-15). No counterexample.
(The non-exact pairs (10,13) of the point blow-ups have all masses 1/3 too, i.e. satisfy the one-sided hypothesis; the
one-sided conclusions hold there as well.)
Remark: the proof does not use "positive realization" except through X+, Z+; the statement is fine as given.

## D20-7 (Corollary P2) -- VERDICT: correct

Theorem 3.53(c) (re-derived: k = |X| - 8 forces #blocks + dim X-sector = 8 with #blocks >= 8, all kappa = 1/2, sigma = 0,
every slack term zero) gives S_X = C psi (+) cap (+) span(u_1..u_8). The block planes are invariant under Pi_X, Pi_Y
(two-subspace blocks, inside psi^perp where Pi = X') and Pi_Z (Pi_Z m = m, Pi_Z p = 0), on which F = P_u + P_v + P_m =
3/2 (three real lines at 60 degrees); on the cap F = 1 + 1 + 0 = 2, so E = 1/2 there; E psi = 0. Hence
E g_x = P_cap g_x / 2 for x in X, and cap perp S_Z: Pi_Z E Pi_X = 0. Then D20-6 gives (a), (b) (with X+ in place of X
the argument does not even need positivity). (c): if |X| <= |Y| <= 11 and k = |X| - 8, (a) gives |Y+| >= 12 > |Y|;
with Theorem 3.53(b) k <= min - 9. (d) is (c) at min = 11. The re-proofs of Theorem 3.55 (inequality parts) and of
Corollary 3.56(1),(3),(4) are correct; note that P2(c) ALSO gives S_A1 cap S_A2 = C psi in (10,10,12), which
Corollary 3.56 does not state (it is K2 of round 2).
Numerics: every equality pair of all 17 realizations ((9,12), (12,12), (10,13), (12,13), (9,13), (13,13), and the new
(11,14) k=3 and (12,14) k=4 of the double blow-up) has max||E g_x - P_cap g_x/2|| <= 2.9e-15, ||Pi_Z E Pi_X|| <=
5.6e-15, ||Pi_Z P_cap|| <= 3e-15. The double blow-up tests both new cases: (11,14,third 12) -> |Y|,|Z| >= 12 (14, 12)
and X has 7 rigid; (12,14, third 11) -> |X|,|Y| >= 12. The only pairs with both sides <= 11 among all realizations
are the (10,11), (11,11) pairs of the three certified examples: all have k = 1 <= min - 9.

## D20-1 (blow-up reduction) -- VERDICT: correct

A d = 19 realization has exactly 30 positive events in contexts (10,10,10) (Theorem 1.6; zero-probability events can be
deleted without changing ψ or the contexts' orthonormality, and d >= 19 always, so a positive (10,10,10) realization of
rank 19 exists). Every event has a neighbour in each other context (s_x = sum_y s_y G_xy). Blow-up of a B-C edge u~v
with coefficients a, b, c, d all nonzero (Proposition 1.10): new B = (B - u) + {a g_u + b e, -conj(b) g_u + conj(a) e}
is orthonormal with span S_B + Ce (checked: <u1|u2> = -conj(a)conj(b) + conj(b)conj(a) = 0), same for C; twins keep
the old neighbourhoods (coefficients nonzero), a triangle through a twin would be an old triangle; c_{u1} = |a|^2 c_u
etc. > 0 since psi perp e; span = C^19 + Ce = C^20; e in S_B' cap S_C', e perp S_A (S_A subset C^19). So a positive
(10,11,11) realization of rank 20. Genericity is not even needed (a vanishing cross overlap only deletes edges).
Pair structure: adding a vector e orthogonal to A', B', C' to both B' and C' keeps every two-subspace block and adds e
to the B-sector of (A,B'), the C-sector of (A,C') and the cap of (B',C') (for (B',C'): b + alpha e = c + beta e
forces b = c in B' cap C' = 0 and alpha = beta). With Lemma 3.5 + Theorem 3.7 (d = 19 => shape (ii), nine blocks per
pair, no sectors, no cap) this gives exactly 9 blocks + B-sector e, 9 + C-sector e, 9 + cap e, so q = l_B = l_C = e
perp S_A. Numerics (`verify_D1.py`): B-C blow-ups (complex coefficients) of H33 and of the point-C blow-up: all
principal angles unchanged (8 blocks each, same kappas), e enters exactly the cap of (B,C) (cap 3 -> 4, |P_cap e| = 1)
and the B-/C-sectors of (A,B), (A,C) (3 -> 4), e in S_B cap S_C to 3e-16, Pi_A e = 0.
The logical consequence ("no positive (10,11,11) in d = 20" => d_min = 20) is correct.

## D20-3 (Lemma T, one-line tail) -- VERDICT: fixable-gap, citation only (Lemma T itself: every step correct)

Every step re-derived:
(1) {g_a} is an ONB of S_A, so sum|lambda_a|^2 = 1, sum s_a lambda_a = <l|psi> = 0; Lemma 1.1 gives |lambda_a|^2 ||h||^2 =
(1-9c_a)/4, summed over the 10 events ||h||^2 = (10-9)/4 = 1/4, so |lambda_a|^2 = 1 - 9c_a.
(2) Edge formula: G_ax = 3 s_a s_x + 2<E g_a|g_x> = 3 s_a s_x + 2 conj(lambda_a)<Pi_X h|g_x> = 3 s_a s_x + conj(lambda_a) phi_x
with v = 2 Pi_X h = Pi_X l (T3). sum|phi_x|^2 = ||Pi_X l||^2 = <l|Pi_A Pi_X Pi_A|l> = nu by (T2) (the 1/4-term
vanishes on l); <g_a|v> = <g_a|Pi_A Pi_X Pi_A|l> = nu conj(lambda_a).
(3) Row: with Sigma_1 = sum_{N_X(a)} s_x phi_x, psi- and v-expansions give s_a(1-3f) = conj(lambda_a) Sigma_1 and
3 s_a conj(Sigma_1) = conj(lambda_a) sum_{x not in N_X(a)} |phi_x|^2, hence 3c_a(1-3f_X(a)) = |lambda_a|^2 sum_out|phi|^2.
Column: <g_x|l> = <g_x|Pi_X l> = conj(phi_x) (uses (T3)), and the psi-, l-expansions in A give
3c_x(1-3f_A(x)) = |phi_x|^2 (1 - sum_{N_A(x)} |lambda_a|^2) >= 0. Both signs correct.
(4) Theorem 3.1: three rigid in A would force |X| >= 12; two rigid in X would force |A| >= 11. (H1): |N_A(x)| >= 4 with
mass <= 1/3 puts deficit >= 4/9 - 1/3 = 1/9 = all of A's deficit on N_A(x), leaving >= 6 rigid. (H2) for |X| = 11
(deficit 2/9): 5 neighbours would leave 6 rigid, 4 neighbours carry >= 1/9; for |X| = 10: <= 3. Correct.
(|X| = 9 is vacuous by Theorem 1.2; not mentioned, harmless.)
(5) Cross pairs of a component S (|S| = s <= 5) all share an X-neighbour; an x with |N_A(x)| <= 3 covers <= 2 cross
pairs: s(10-s) <= 2|X|. |X| = 11: s <= 3, each a in S must meet >= 7 others through <= 2|N_X(a)| pairs, so |N_X(a)| = 4;
s = 1 fails (8 < 9); s >= 2 gives a D_X-edge with two disjoint 4-sets of deficit >= 1/9 each = 2/9, leaving 3 rigid
X-events. |X| = 10: s <= 2 and 6 < 8. So D_X is connected. Correct.
(6) On a D_X-edge <a|Pi_X|a'> = 0 and (T2) gives (3/4)s_a s_a' + (nu - 1/4)conj(lambda_a)lambda_a' = 0; nu = 1/4 impossible;
r = lambda/s, conj(r_a) r_a' = -K, K = 3/(4nu - 1) != 0, all r_a != 0 (every vertex has a D_X-edge). K < 0: one phase,
sum c r = sum s lambda = 0 impossible. K > 0: alternating phases (bipartite), moduli R and S = K/R on the two sides;
PR = QS and PR^2 + QS^2 = 1 give RS(P+Q) = RS = 1, so nu = 1. Correct.
Numerics (`verify_T.py` part 1, own code): on all realizations with a 10-event context of rank-1 E-image (both point
blow-ups, the complex blow-up, two degenerate ones) (T1)-(T3) hold to 5e-15 with X = 12-context (nu = 0) and with
X = 13-context (nu = 1); ||h||^2 = 1/4, |lambda|^2 = 1-9c, edge/row/column formulas, D_X edge identity all to <= 1e-14.
There |X| >= 12, A has 8 rigid events, |N_A(x)| reaches 4 and D_X has no edges -- exactly the steps that need
|X| <= 11 fail, so the examples are consistent with the lemma (nu = 0 with |X| = 12 shows |X| <= 11 is necessary).
Citation to fix: "(T1)-(T3) cannot hold when S_A cap S_X = C psi; by Corollary 3.56 this is the case in every partition
with at most 32 events". Corollary 3.56 does not give S_A1 cap S_A2 = C psi for the two 10-event contexts of
(10,10,12); that case follows from D20-7(c) (or round-2 K2). With that citation the clause is true for every pair
(A, X), |A| = 10, |X| <= 11, of every partition below 33.
Remarks on the "special cases": (a) (Theorem 3.7, d = 19 shape (i)) is correct: some pair of tail lines is orthogonal,
the remaining context plays A, E_T = l_A l_A^* - 1/2, 2h = l_A, (T3) holds for every X, nu = |<l_A|l_X>|^2 < 1 since
S_A cap S_X = C psi in d = 19. (b) "nu = 0 is hypothesis (H) of Lemma 3.54" is loose: Lemma T at nu = 0 is (H)(i)+(ii)
PLUS the rank-one hypothesis (T1) (which implies (H)(iii)); in Theorem 3.55(a) (T1) holds, so the re-proof there is fine.

## D20-4 (Theorem A') -- VERDICT: correct (conditional only on Lemma T, D20-2 and Corollary 3.56(4), all verified)

Checked: in shape (i) the block count of a pair is 8 + (blocks of the tail pair): (Cl, B_T): l in B_T impossible
(A' cap B' = 0), l perp B_T <=> x1 = x2 = 0 gives an A-sector, otherwise one block; (Cl, C_T): <=> x1 = z = 0;
(B_T, C_T): cap q plus the lines e2, c with <e2|c> = g, block iff g > 0. With |x1|^2 = -g conj(x2) z: x1 = 0 <=> some
pair has 8 blocks. (T1): E = 0 on psi and on the trines, T invariant, so E g = <l|g> E_T l on S_A. (T2): Pi_A Pi_X Pi_A
= P on psi, u_j -> Pi_A(v_j/2) = u_j/4 (resp. Pi_A(m_j/2) = u_j/4), l -> nu_X l. (T3): 2X_T E_T l = X_T l + 2X_T Y_T l since
E_T = ll^* + B_T + C_T - 3/2. B_T C_T l = x1 e1 + g z e2 and C_T B_T l = x1 e1 + g x2 c (re-derived). Cases g = 0 /
z = 0 / x2 = 0 give (T3) for X = B or C; |X| = 11, positive, so Lemma T gives l in S_X, contradicting
S_A cap S_X = C psi. Realness: rephase l (x1 > 0) and e2, e3, c by a common phase (x2 > 0); then z = -x1^2/(g x2) < 0
and h x3 = z - g x2 real. Sector bookkeeping with 9 blocks: (A,B) A-sector 9-9 = 0, B-sector 1, no cap/complement
(19 = 18 + 1); (B,C): cap 1, sectors 0. Correct.
Numerics (`verify_T.py` part 2): projector models C psi (+) 8 trines (+) C^3-tail with random complex tails in the
four sub-cases (100 each): (T1), (T2) to 7e-16; ||Pi_X(2h - l)|| = 2||X_T Y_T l|| to 1e-15; both tail formulas to 1e-16;
tr(A'B'C') = -1; block/cap/sector counts exactly as claimed: (i-gen) (9,0,0,1), (9,0,0,1), (9,1,0,0); g = 0: (B,C) has
8 blocks with sectors 1,1; x1 = z = 0: (A,C) 8 blocks; x1 = x2 = 0: (A,B) 8 blocks.

## D20-5 (Theorem B') -- VERDICT: correct (conditional on Lemma T and Corollary 3.56(3))

Dimension counts re-derived: (A1,A2): 2b + 2(9-b) + dim J = 19 => dim J = 1; (Ai,C): A' + C' = W (19 = 9 + 10) so no
joint complement, sectors 9-b and 10-b. b = 8 => kappa = 1/2, sigma = 0, slack terms vanish => common trines. With
common trines T = C^3, A1_T = <l1>, A2_T = <l2>, C_T a plane, tr = <l1|l2><l2|C_T l1> = 0. If l1 perp l2:
2C_T E_T l1 = C_T l1 + 2<l2|l1> C_T l2 = C_T l1 ((T3) for X = C, |C| = 11). If <l2|C_T l1> = 0: 2P_{l2}E_T l1 =
(<l2|l1> + 2<l2|C_T l1>) l2 = P_{l2} l1 ((T3) for X = A2, |X| = 10; re-derived <l2|E_T l1> = <l2|l1>/2 + <l2|C_T l1>).
(T1), (T2) as in D20-4. Lemma T => l1 in S_X, contradicting Corollary 3.56(3). (10,10,10) in d = 20: three tail lines
with zero triple product, l_i perp l_j, X = A_k: <l_k|E_T l_i> = <l_k|l_i>/2 + <l_k|l_j><l_j|l_i> = <l_k|l_i>/2, so
(T3) holds; same contradiction. Correct.
Numerics (`verify_T.py` part 3): 300 random complex (10,10,11) tails of each kind: max ||Pi_X(2h - l1)|| = 2.6e-15,
tr(A1'A2'C') = -1 to 5e-16; 300 random (10,10,10) tails: max ||Pi_{A_k}(2h - l_i)|| = 1.5e-15.

## D20-2 (shape lemma, (10,11,11), d = 20) -- VERDICT: correct

A' (+) B' = A' (+) C' = W, B' cap C' = Cq, B' + C' = W follow from Corollary 3.56(4) by dimension count. Blocks in {8,9}
(upper bounds dim A' = 9, dim B' - dim cap = 9). Eight blocks => all slack terms of Theorem 3.53(a) vanish => planes
invariant under all three projections, acting as trines (also when the 8-block pair is (B,C): then Pi_A perp cap, i.e.
q perp S_A). B' = (+)_j C v_j (+) B_T and C' = (+)_j C m_j (+) C_T (the projections commute with the decomposition), so
B' cap C' = B_T cap C_T = Cq, q in T. Each trine contributes <u|v><v|m><m|u> = -1/8, so tr(A_T B_T C_T) = 0 (and the
other order is its conjugate). <l|B_T C_T|l> = |x1|^2 + g conj(x2) z. All re-derived; model check above.

## D20-8 ((i-gen) partial facts) -- VERDICT: correct (all six items re-derived; they do not close (i-gen))

* x1^2 <= 1/8: for the pair (B,C) the eight trine blocks have m_BC = u (in S_A) and p_BC perp S_A, so they contribute 0
  to the slack identity; the tail block (e2, c), kappa = g, and cap e1 give 2x1^2 = g(1-g)|<m|l>|^2 - g(1+g)|<p|l>|^2
  <= g(1-g) <= 1/4. Correct.
* B-tails real up to a phase: with w_c = (sqrt3 s_c, gamma_c) (gamma_c = coordinates of the C-tail in (e1, c)) and
  W_b = (sqrt3 s_b, K^* beta_b), the B-C edge formula is G_bc = W_b^* w_c; M(N) := sum_{c in N_C(b)} w_c w_c^* satisfies
  M(N) W_b = sum_c w_c <g_c|g_b> = (sqrt3 s_b, (beta_1, g beta_2)) = (sqrt3 s_b, Gamma beta_b) (non-edges have overlap 0).
  So W_b^* M(N) W_b = 3c_b + beta^* K Gamma beta is real, and beta^* K Gamma beta = 2<t_b|E_T C_T|t_b> =
  2<t_b|l><l|C_T|t_b> + <t_b|C_T|t_b>; Im = x1(gz - x2) Im(conj(beta1) beta2) (re-derived), gz - x2 = -(x1^2+x2^2)/x2 != 0.
* v2_B = 3x1 e1 + (x2 - 2x1^2/x2) e2 = sqrt(nu_B) v1hat + (2 x1 sqrt(nu_B)/x2) what; Delta_B = 4x1^2 + 4x1^4/x2^2 =
  4x1^2 + 4g^2z^2; Delta_C = 4x1^2 + 4g^2x2^2; ||v2|| = 2||X_T h|| <= 2||h|| = 1 (no need for Lemma 3.3).
* 4||E_T t||^2 = ||t||^2 + 8 Re(<t|l><l|C_T t>) for t in B_T (re-derived), and <l|C_T v1hat> = 0,
  <l|C_T what> = x1 sqrt(nu_B)/x2 give 1 - 9c_b = u^2 + w^2 + 2 eps u w, eps = 4 x1 nu_B/x2; PSD of 4||E_T t||^2 gives eps <= 1.
* f_X(a) bound: M(X) = diag(3, nu + Delta) (uses <psi|v2> = 0), M(N_a) w_a = (sqrt3 s_a, <v2|g_a>) = diag(1, nu) w_a
  (uses <v2|l> = nu, from tr(A_T X_T Y_T) = 0), so M(N_a^c) w_a = diag(2, Delta) w_a and Cauchy-Schwarz with e1 gives
  12 c_a <= 3(1-f)(6c_a + Delta|lambda_a|^2). Correct.
* 3c_a(2 - 3(f_B + f_C)) = |lambda_a|^2 (nu_B + nu_C - 4||Q_a h||^2): from Q_a g_a = 3 s_a Q_a psi + 2 lambda_a Q_a h =
  (g_a + 3 s_a psi + 2 lambda_a h)/2, inner products with psi and h, <h|g_a> = lambda_a <l|E|l>, <l|E|l> = nu_B + nu_C - 1/2,
  ||h||^2 = 1/4. Correct; this identity needs only (T1).
Numerics: `verify_P1M.py` (20000 random real (i-gen) tails): tail trace, Delta_B, Delta_C, the v2 decomposition and the
quadratic form to <= 2.5e-15; x1^2 <= 1/8, eps <= 1, ||v2||^2 <= 1 never violated. `verify_D8.py`: the last identity
holds to 1.9e-15 on all five realizations with a 10-event context of rank-1 E-image (they have nu_B + nu_C = 1).

## D20-9 (erratum to exclusions/13 section 6) -- VERDICT: correct

Exact arithmetic (`verify_P1M.py`): {2, (3/2)^18}: sum f = 29, sum f(f-3/2)^2 = 1/2 (needed 5/4), sum f(f-1)(f-2) = -27/4
(needed -6). {1, 2, 2, (3/2)^16}: 19 eigenvalues, 29, 5/4, -6. (The third moment is implied by the first two, since
f(f-3/2)^2 = f(f-1)(f-2) + f/4.) The corrected spectrum is attained by a shape-(i) tail with g = 0 (B_T = <e1,e2>,
C_T = <e1,e3>, l in <e2,e3>): F_T spectrum {1, 2, 2} (checked), consistent with nu_B + nu_C + g^2 = 1. The remark's
conclusion is unaffected. (exclusions/13 section 6 in the repository still shows the wrong example.)

## dim19 entry 2, P1 (quantitative 3-path coupling) -- VERDICT: correct

(F-1)(F-2) = E^2 - 1/4 + (9/4)P (expand F = E + 3/2 + (3/2)P with EP = PE = 0). For g, g' in S_X, (F-1)g = (Pi_Y + Pi_Z)g,
so <x|(F-1)(F-2)|x'> = <x|(Pi_Y+Pi_Z)^2 - (Pi_Y+Pi_Z)|x'> = T_xx'. Hence T_xx' = <Eg_x|Eg_x'> + (9/4)s_x s_x' for x != x',
and Cauchy-Schwarz with ||Eg||^2 = (1-9c)/4 = (9/4)delta gives the bound. P1' (uncoupled => T = 0 => cc' <= dd' <=>
c + c' <= 1/9), P1'' (c + c' <= 1/9 leaves 8 rigid events, Theorem 3.1; positivity not needed) and the generalization
(M_TT = I/4 - (9/4)s_T s_T^T >= 0 => c(T) <= 1/9) are correct. T_xx' = (Y^3)_xx' within a context (3-walks x-y-z-x' with
y, z in the two other contexts). Numerics (`verify_P1M.py`): bound holds on all 17 realizations (~4000 pairs), equality
to 1.5e-15 on H33, the blow-ups and the degenerate ones (the equality pairs are those with Eg_x, Eg_x' parallel, e.g.
rigid pairs), strict on the certified ones (max lhs - rhs = -0.009, -0.021, -0.015, as reported). The "honest overlap
note" (P1' also follows from Proposition 3.14's contraction; P1'' is Proposition 3.13's first bullet) is accurate.

## dim19 entry 3, the M identity and its consequences -- VERDICT: fixable-gap (identity correct; one stated consequence false)

Correct: E = (F - 3/2)(1 - P), E^2 = (F - 3/2)^2 - (9/4)P; V^* F^k V = G^{k+1}; p(t) = t(t - 3/2)^2 = t^3 - 3t^2 + (9/4)t and
p(1+y) = y^3 - (3/4)y + 1/4, so M = V^*E^2V = I/4 - (3/4)Y + Y^3 - (9/4)ss^T (no Y^2 term). (Y^3)_xx = 0 by
triangle-freeness, M_xx = (9/4)delta_x (Lemma 1.1). M >= 0 is automatic: Gs = 3s, so M = p(G)(1 - ss^T/3) with
p >= 0 on [0,3] = spec range of G (G = V^*V has the nonzero spectrum of F = sum of three projectors). P1 is exactly the
2x2-minor of M on one context. Cross-context consequence (a, b non-adjacent, (Y^3)_ab = 0 => M_ab = -(9/4)s_a s_b =>
c_a + c_b <= 1/9): correct. Numerics: identity to 2.0e-15, diag to 5e-15, min eig M >= -2.3e-16 on all 17 realizations;
the 60 cross pairs without 3-walk (all involving the probability-0 event of the degenerate realizations) satisfy it.
FALSE: "The only other cubic without y^2 term that is >= 0 on spec(Y) in [-1,2] (up to cone generators) is
(2-y)(1+y)^2". The cone {a y^3 + b y + c >= 0 on [-1,2]} has the one-parameter family of extreme rays
f_r = (y - r)^2 (y + 2r) = y^3 - 3r^2 y + 2r^3, r in [1/2, 2] (double root r in [1/2,2], third root -2r <= -1), plus
(2-y)(1+y)^2. E.g. f_1 = y^3 - 3y + 2 = (y-1)^2(y+2) >= 0 on [-1,2] is not a nonnegative combination of p1, p2, 1+y,
2-y, 1 (matching coefficients forces 19/4 + (27/4)beta + 3gamma + eps = 2, infeasible).
Corrected statement: every cubic f >= 0 on [-1,2] without y^2 term gives a PSD matrix f(Y) - (f(2)/3) s s^T (automatic,
a spectral function of G), with diagonal f(0) - (f(2)/3)c_x; for f_r this is 2r^3 - kappa_r c_x, kappa_r =
(2-r)^2(2+2r)/3. M (r = 1/2) is the unique member whose diagonal vanishes at rigid events, and for the
cross-context consequence the bound c_a + c_b <= 2r^3/kappa_r = 3r^3/((2-r)^2(1+r)) is increasing in r, so r = 1/2
(c_a + c_b <= 1/9) is the best. So the qualitative conclusion ("M is the useful one; no information beyond the zero
pattern") stands, but the classification of the cubics is wrong.

### Log addendum
* Added four vertex-split realizations to the test set (`rlz.split`: replace g_u by twins a g_u + b e, -b g_u + a e
  with a new direction e in no other context): point split (10,12,12) d=21 (positive, 34 events), line split
  (9,13,12), double point split (11,12,12) d=22, point-C blow-up + B-line split (10,13,13) d=22. All checks re-run
  (`verify_P.log`, `verify_T.log`, `verify_P1M.log`, `verify_D8.log`): 28/28 Lemma P(4) predictions true, every
  equality pair exact with E g_x = P_cap g_x/2, P1 and the M identity hold, D20-8 identity holds.
  The point split (10,12,12) is a further instance of (T1)-(T3) with nu = 0 for BOTH other contexts (|X| = 12):
  consistent with Lemma T, and it shows again that |X| <= 11 cannot be relaxed to 12.
* Round-2 scripts check_onethird.py, check_lemmaT.py re-run: output matches the claims.

## SUMMARY OF VERDICTS (session 1, complete)
| claim | verdict | note |
|---|---|---|
| D20-6 Lemma P | correct | every step re-derived; 28 numerical instances incl. zero-probability events |
| D20-7 Corollary P2 | correct | also gives S_A1 cap S_A2 = C psi in (10,10,12) (not in Cor 3.56) |
| D20-1 blow-up reduction | correct | genericity not needed; pair structure checked numerically on analogues |
| D20-3 Lemma T | fixable-gap (citation only) | lemma fully correct; "by Corollary 3.56 ... every partition <= 32" misses (A1,A2) of (10,10,12): cite D20-7(c)/K2; remark (b) "nu = 0 is (H)" needs (T1) too |
| D20-4 Theorem A' | correct | conditional on Lemma T, D20-2, Cor 3.56(4) |
| D20-5 Theorem B' | correct | conditional on Lemma T, Cor 3.56(3) |
| D20-2 shape lemma | correct | |
| D20-8 (i-gen) facts | correct | partial; does not close (i-gen) |
| D20-9 erratum | correct | corrected spectrum realized by a g = 0 tail |
| dim19 P1 | correct | equality on H33/blow-ups, strict on certified |
| dim19 M identity | fixable-gap | identity and P1/cross-context consequences correct; "only other cubic is (2-y)(1+y)^2" false (family (y-r)^2(y+2r), r in [1/2,2]) |
Side finding: pair_intersection.Real rephasing is wrong for complex realizations (harmless for the real test set).
