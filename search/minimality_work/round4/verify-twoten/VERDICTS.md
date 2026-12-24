# VERDICTS: adversarial referee of the round-3 twoten claims (round 4)

Referee started 11:16 UTC; deadline 12:40 UTC. Inputs: CONTEXT2/3/4.md, exclusions/13-pair-reduction.md,
round3/twoten/NOTES.md (entries 2-9, FINAL REPORT), round4/verify-twoten/claims.json.
Test realizations: round3/verify-d20/rlz.py (base 7 + extra (double/complex blow-ups, degenerate ones with a
probability-0 event, blow-ups of certified) + splits) and round3/twoten/lib.py. Scripts of this referee: ref_*.py here.
Verdicts are appended as soon as reached.

## SPLIT -- CORRECT
Re-derived: g_u' = a g_u + b e, g_u'' = -conj(b) g_u + conj(a) e are orthonormal (<g_u'|g_u''> = -conj(a)conj(b) +
conj(b)conj(a) = 0), orthogonal to X - u; g_u = conj(a) g_u' - b g_u'' (so psi stays in span X) and e = conj(b) g_u' +
a g_u'' (span grows by exactly Ce); <g_y|g_u'> = a<g_y|g_u>, <g_y|g_u''> = -conj(b)<g_y|g_u>, nonzero iff y ~ u since
a, b != 0, so N(u') = N(u'') = N(u) and a triangle through u' would be one through u; c_u' = |a|^2 c_u, c_u'' = |b|^2 c_u;
Pi_X^new = Pi_X - g_u g_u^* + (g_u g_u^* + ee^*) = Pi_X + ee^*, other projectors and P unchanged, so
E_new = E (+) (1 - 3/2) = E (+) (-1/2).  MERGE: Prop 3.13's proof (exclusions/04) contracts any D-independent class by
summing state-weighted vectors (norm^2 = sum of probabilities, span contains psi, quotient triangle = forbidden 3-path or
original triangle); twins have no 3-path (it would close a triangle), so it applies; dimension cannot grow (new vectors
in the old span); Lemma 1.1 on the merged event gives c' + c'' <= 1/9.
Numerics (ref_checks.py split): all 21 rlz.py realizations (incl. complex blow-ups and degenerate ones with a
probability-0 event) x 3 contexts, complex a = 0.6e^{0.3i}, b = 0.8e^{-1.2i}: validity, twins' neighbourhoods = N(u),
rank +1, spectrum(E_new) = spectrum(E) + {-1/2}, probabilities |a|^2 c_u, |b|^2 c_u, merge back restores rank: max error
7.4e-15, 0 triangles.

## UPWARD -- CORRECT
(a) split a C-event ((10,10,10)->(10,10,11)->(10,10,12)) or a B-event ((10,10,11)->(10,11,11)); positivity kept.
(b) every context has >= 9 events (c <= 1/9) and a 9-event context forces >= 12 in both others (Thm 1.2), so the third
context of a (10,10) pair has 10, 11 or 12 events if <= 12; splits lift 10, 11 to 12: negation of ">= 13" <=>
(10,10,12) realizable.  n = 30 forces (10,10,10) (9 forces 33), so excl(10,10,10) <=> n_min > 30 (n_min >= 30, Cor 1.3);
d = 19 forces (10,10,10) (Thm 1.6, RESULTS l.100), so excl(10,10,10) => d_min = 20 (H33 gives 20).  Partitions with
n <= 32 and all sizes >= 10: (10,10,10), (10,10,11), (10,10,12), (10,11,11), and the first two split into both others,
so n_min = 33 <=> neither (10,10,12) nor (10,11,11).  (c) Cor 3.56.1 gives d >= |C| + 9 = 20, 21; a C-split of a
hypothetical d = 19 (10,10,10) has d = 20, a double one d = 21; so raising either bound excludes d = 19.  (Note: (c) is
conditional on a d = 19 realization; "attained" means "would be attained".)  Numerics: split part of ref_checks.py.

## MERGEQ -- CORRECT
=>: split(s) of a C-event (resp. B-event) create twin pairs/triples, which are D-non-adjacent.  <=: Prop 3.13's
contraction (exclusions/04, proof of Prop 3.13; the merging step is valid for any realization, its 30-32 hypothesis is
only used for the chi(D) >= 10 conclusion).  Simultaneous contraction of several classes: contracting one class leaves
the other events' neighbourhoods and the A-B, A-C, B-C adjacencies among them unchanged, and the merged vertex's
D-neighbours are among the union of the class members' D-neighbours, so a proper colouring of D_C stays proper; a
colouring of 12 vertices with <= 10 colours refines to exactly 10 classes (sizes 2+2 or 3 among singletons).  Contexts
stay >= 10 (so Thm 1.2 is not contradicted; in fact any contraction is a valid realization).  Minimal counterexample:
a D_X non-edge (in particular twins) contracts to n_min - 1 events.  The labels "D_B or D_C" in the (10,11,11) item mean
the two 11-event contexts.
Numerics (ref_checks.py merge): every D_X non-edge found in the 21 realizations (blow-ups, degenerate, blown-up
certified, splits) was contracted: valid realization each time (errors <= 6e-15, 0 triangles, dimension never grows).

## SECTOR -- CORRECT
(S1) q in S_Y cap S_X^perp: Pq = 0 (psi in S_X), Pi_X q = 0, Pi_Y q = q, so Eq = q + Pi_Z q - 3q/2 = Pi_Z q - q/2;
<Eq'|Eq> = <q'|Pi_Z|q> - <q'|Pi_Z|q>/2 - <q'|Pi_Z|q>/2 + <q'|q>/4 = <q'|q>/4; <q|Eg_z> = <Eq|g_z> = <q|g_z> - <q|g_z>/2.
(S2) ||P_Q g_z||^2 = sum_i |<q_i|g_z>|^2 = 4||P_Q E g_z||^2 <= 4||Eg_z||^2 = 1 - 9c_z (Lemma 1.1).
(S3) a in Q_Y^X, b in Q_Y^Z, <a|b> = c in (0,1): Ea = Pi_Z a - a/2, Eb = Pi_X b - b/2 (S1 for the pair (Z,Y));
<Ea|Eb> = <a|Pi_Z Pi_X|b> - <a|Pi_Z b>/2 - <Pi_X a|b>/2 + c/4 = beta + c/4 since Pi_Z b = 0 = Pi_X a; with
G = [[1,c],[c,1]], M = [[1/4, beta + c/4],[conj, 1/4]]: tr(P_span E^2) = tr(G^-1 M) = (1/2 - 2c Re beta - c^2/2)/(1-c^2),
so 4tr = 2 - 8t.  Principal planes are mutually orthogonal, so the trace adds over them; c = 1 vectors (in Q^X cap Q^Z,
Ev = -v/2) and c = 0 / unpaired vectors (4||Ev||^2 = 1) contribute 1 each: 4tr(P_V E^2) = dim V - 8 sum t_i.  Budget:
P_V <= Pi_Y, E^2 >= 0, 4tr(Pi_Y E^2) = sum_Y (1 - 9c_y) = |Y| - 9.  t_i <= 1/8: the 2x2 compression of 4E^2 is >= 0 and
has <a|4E^2|a> = 1 on a unit vector, so its trace 2 - 8t_i >= 1.  Phase-invariant form used in SC:
c Re beta = Re(<b|a><a|Pi_Z Pi_X|b>) after the phase making <a|b> real -- checked.  All derived consequences of entry 5
((10,10,11): |<q_A|g_b>|^2 <= u_b and t >= 0; (10,10,12): tr(P_{Q^A} Pi_B) <= 1 and, if Q^A cap Q^B = 0, budget 3 against
4 - 8(t1+t2), so t1 + t2 >= 1/8; nine-block pair: 4tr(P_W E^2) = (|Y| - 9) - (|Y| - 10) = 1) re-derived: correct.
Numerics (ref_checks.py sector, 21 realizations incl. complex and degenerate): S1 <= 4e-15, <q|Eg_z> = <q|g_z>/2
<= 2e-15, S2 min slack -4.7e-15 (equality cases: H33, blow-ups, splits, degenerate) and 0.025-0.08 (certified and
their blow-ups), S3 formula (phase-invariant t) <= 1.3e-13 (e.g. (10,11,29), Y = 29: dim V = 28, 4tr = 20 = budget,
max t = 0.1207 <= 1/8); every budget satisfied, every t_i <= 1/8.

## TRINE -- CORRECT
Pi_Y u = v/2 gives <v|u> = <v|v>/2 = 1/2 (so <u|v> = 1/2); ||w||^2 = 2 - 1 = 1, <w|u> = 1/2, <w|v> = -1/2; S_Z = Cw (+)
(S_Z - Cw) with the second summand orthogonal to u, v, so Pi_Z u = w/2, Pi_Z v = -w/2; with Pu = Pv = 0:
Eu = u + v/2 + w/2 - 3u/2 = (v + w - u)/2 = 0, Ev = u/2 + v - w/2 - 3v/2 = (u - w - v)/2 = 0, Ew = Eu - Ev = 0.
Numerics (ref_checks.py trine): for every ordered pair (X,Y) of every realization, 20 random complex u in the
kappa = 1/2 eigenspace (dimension 8 wherever present), v = 2 Pi_Y u, w = u - v: the hypotheses held in all cases that
have such an eigenspace (H33, blow-ups incl. complex, degenerate, splits) and then ||Eu||, ||Ev||, ||Ew|| <= 2e-15.  The
certified examples have no kappa = 1/2 pair (nothing to test).  No counterexample possible: the proof is 2 lines.

## CONN -- FIXABLE-GAP (positivity must be in the statement; consequence unaffected)
The proof is right for realizations with all events of positive probability: for a component (X_i, Y_i) put
v_i = Pi_{X_i} psi, w_i = Pi_{Y_i} psi.  Then Pi_Y v_i = w_i and Pi_X w_i = v_i (an X_i-vector has Y-overlaps only in
Y_i and vice versa), so v_i = Pi_X Pi_Y v_i, hence v_i in S_X cap S_Y and v_i = w_i (this is the argument of Thm 3.16,
exclusions/04, which states c(X_i) = c(Y_i) and v = x = y).  The v_i are pairwise orthogonal (disjoint orthonormal
supports) and nonzero iff the component carries positive probability; an isolated x gives v = s_x g_x, w = 0.
GAP: the claim says "In any realization".  With probability-0 events the statement is FALSE: rlz.py's
"degen split B-line, e in C (9,13,13)" has, for the pair (A,C), 2 components and an isolated event (the probability-0
e) but dim(S_A cap S_C) = 1; "degen split point, e in C (10,12,13)" has 5 components for (B,C) with
dim(S_B cap S_C) = 4 (ref_checks.py conn).  Similarly "every pair support with a 10-event context is connected" fails
for a (10,10,11) obtained from a hypothetical (10,10,10) by adding a probability-0 C-event orthogonal to everything.
Corrected statement: "In any realization, a pair support (X,Y) has at most dim(S_X cap S_Y) components that carry
positive probability, and every isolated vertex has probability 0.  Hence in a realization of an open partition with
all events of positive probability (no loss for minimality: delete probability-0 events), every pair support involving
a 10-event context is connected, in every dimension."  (CONTEXT2's notation c_x > 0 is the intended convention.)
Literature remark checked: exclusions/04 (Thm 3.16) proves c(X_i) = c(Y_i) without bounding the number of components;
exclusions/03-04 state connectivity only in d = 19 (consistent with the claim).

## NT -- CORRECT  (main claim; every step re-derived)
Setting: positive realization of (10,10,x), x <= 12, A, B the 10-contexts.  Cited results checked: Cor 3.62 (verified,
exclusions/13) applied to (A,B) AND to (B,A) gives S_A cap S_B = C psi, nine blocks, no sector on either side, so
A' = span(u_j), B' = span(v_j); Cor 3.2 (exclusions/03: no rigid event in any context of (10,10,10/11/12)); Lemma 1.1;
Thm 3.53 step 1 (tr(Pi_X Pi_Y Pi_Z) = 0 in both cyclic orders).
1. kappa_j = 1/2: Pi_B u_j = kappa_j v_j = v_j/2, Pi_A v_j = u_j/2, w = u_j - v_j = sqrt(2(1-kappa)) m_j = m_j in S_C,
   and S_C - Cm_j is orthogonal to p_j (p_j perp S_C) and to m_j, i.e. to plane j: TRINE applies, E = 0 on psi and
   planes 1..8, so E g_a = <u_9|g_a> E u_9 = lam_a E l.
2. sum_A ||Eg_a||^2 = ||El||^2 sum_A |lam_a|^2 = ||El||^2 (l in S_A) and = sum (1-9c_a)/4 = 1/4; so |lam_a|^2 = 1-9c_a > 0.
3. Pi_A Pi_B = P + sum_j kappa_j u_j v_j^*, Pi_C u_j = m_j<m_j|u_j> = m_j/2, <v_j|m_j> = -1/2 (j <= 8), Pi_C l, Pi_C l'
   only see C_T (l, l' perp psi, m_j): tr(Pi_C Pi_A Pi_B) = 1 + 8(1/2)(-1/4) + kappa<l'|P_CT|l> = kappa<l'|P_CT|l> = 0.
   El = kappa l' + P_CT l - l/2, and Pi_B P_CT l = <l'|P_CT|l> l' (C_T perp psi, v_1..v_8), so
   2 Pi_B El = (kappa + 2<l'|P_CT|l>) l' = kappa l' = Pi_B l.
4. Edge formula (a ~ b: no common C-neighbour, <a|F|b> = 2<a|b>, F = 3/2 + 3P/2 + E): <g_a|g_b> = 3s_a s_b + 2<Eg_a|g_b>
   = 3s_a s_b + conj(lam_a)<v2|g_b>.  Row: s_a(1-3f_B(a)) = conj(lam_a) sum_N phi_b s_b and, from <g_a|v1> =
   kappa^2 conj(lam_a), conj(lam_a)(kappa^2 - sum_N |phi_b|^2) = 3s_a sum_N s_b conj(phi_b); multiplying gives
   3c_a(1-3f_B(a)) = |lam_a|^2(kappa^2 - sum_N|phi_b|^2) >= 0 (sum over all b is ||v1||^2 = kappa^2).  Column likewise
   with <g_b|l> = <g_b|v1> = conj(phi_b) and sum_A |lam|^2 = 1.  Any 4 events of a rigid-free 10-context have mass > 1/3
   (else 6 events would carry >= 2/3 with each < 1/9), so all A-B degrees <= 3.
5. A component S of D_B (on A; a ~ a' iff disjoint B-neighbourhoods) with |S| <= 5 needs a common B-neighbour for each of
   the |S|(10-|S|) cross pairs; a B-event with <= 3 A-neighbours covers <= 2 of them: |S|(10-|S|) <= 20 => |S| <= 2;
   then a in S needs >= 8 partners through <= 3 B-neighbours x 2 others = 6.  So D_B is connected (hence has edges).
6. <g_a|Pi_B|g_a'> = (3/4)s_a s_a' + (kappa^2 - 1/4)conj(lam_a)lam_a' (a != a'), and = 0 on D_B-edges; kappa = 1/2 is
   impossible (s > 0); kappa > 1/2: conj(r_a)r_a' = -K < 0 forces a bipartite D_B (else phase clash) with r = R eta /
   -S eta, RS = K; sum c r = <l|psi> = 0 gives R x = S(1-x), and sum c|r|^2 = 1 = R^2 x + S^2(1-x) = RS, so
   3/(4kappa^2-1) = 1, kappa = 1, contradiction; kappa < 1/2: all r_a share one phase, sum c r != 0, contradiction.
Numerics: ref_nt_model.py (200 random abstract models with 8 trine planes, random 9th block and random C_T, d = 20..26):
steps 1, 3, 6 as operator identities, max error 9.7e-15.  ref_tail.py: the one-line-tail identities (T1, edge
formula, row, column, Gram) on every (realization, context) of rlz.py with a one-line tail and E|_W = 0 (blow-ups incl.
the complex one, degenerate, splits; 7 cases x 2 contexts): errors <= 1e-14.  The examples have nu = ||Pi_X l||^2 in
{0,1} only (the theorem says nu = kappa^2 in (0,1) is impossible), consistent.
Remarks: (i) the claim's "unverified D20-5" is outdated (D20-5 was verified in round 3); NT's "8 common trine planes"
(planes invariant under all three projectors carrying trines) is equivalent to its hypothesis, so it does reprove
that part of D20-5 in every d and for (10,10,12). (ii) Positivity convention needed only through Cor 3.62/Cor 3.2.

## SC -- CORRECT  (main claim; every step re-derived)
(10,10,11), positive.  Cor 3.62 for (A,C), (B,C): C-sectors are 1-dim (dim C' = 10 = 9 blocks + sector); for (A,B):
nine blocks, no sectors, no cap.  Q_C^A cap Q_C^B = S_C cap S_A^perp cap S_B^perp = S_C cap J_AB, so q_A || q_B <=>
S_C cap J_AB != 0.  Non-parallel case: V = span(q_A,q_B), psi perp V, W = S_C - (psi + V) has dim 8.  (S3) with
Y = C, X = A, Z = B: 4tr(P_V E^2) = 2 - 8t (t = 0 if <q_A|q_B> = 0; the phase-invariant t equals c Re beta/(1-c^2));
budget 4tr(Pi_C E^2) = 2 and E psi = 0: 4tr(P_W E^2) = 8t, so 0 <= t <= 1/8.  For x in S_C - psi:
Ex = Pi_A x + Pi_B x + x - 3x/2 = Tx, so tr(P_W E^2) = tr(P_W T^2).  T reduces psi^perp with spectrum 1/2 +- kappa_j
(p_j, m_j) and -1/2 on J (no sectors, no cap), so the nine smallest eigenvalues of T^2 on psi^perp are the
(kappa_j - 1/2)^2 < 1/4; Ky Fan (W subset psi^perp, dim 8): sum of the 8 smallest <= tr(P_W T^2) = 2t.  t = 0: TW = 0,
ker T cap psi^perp = span{m_j : kappa_j = 1/2}, so >= 8 kappa's are 1/2; if all nine are, A', B' are isoclinic and
u -> u - 2Pi_B u is an isometry A' -> M, so principal pairs can be chosen with W = span(m_1..m_8).  q_A perp W and
perp S_A, q_B perp W and perp S_B, so V perp planes 1..8, S_C = psi + span(m_1..m_8) + V and p_j perp S_C: eight common
trine planes, excluded by NT.  (10,10,12): dim V = 3 when dim(S_C cap J) = 1 (cosines 1 and c), 4tr(P_V E^2) = 3 - 8t,
budget 3, W of dim 8: identical; dim V = 4: 4tr(P_W E^2) = 8(t1+t2) - 1 >= 0 on a 7-dim W, equality => TW = 0 =>
(after rotation) W = span(m_1..m_7), V perp planes 1..7, p_j perp S_C: seven common trine planes.  All correct.
Numerics: ref_checks.py kyfan on 21 realizations x 3 contexts: E = T on S_Z - psi (<= 8e-15), the identity
4tr(P_W E^2) = |Z| - 9 - 4tr(P_V E^2) (<= 2e-14), Ky Fan holds everywhere (equality 0 = 0 on trine structures; e.g.
(10,11,29), Z = 11-context: 0.316 <= 1).  No (10,10,11) instance exists, so the conclusion itself is untestable.
Remark: as stated ("every (10,10,11) realization") it presupposes the standing positivity convention (Cor 3.62 is
proved for positive realizations; with probability-0 C-events the sectors could have other dimensions).

## HALL -- CORRECT (one cosmetic slip)
c(S) <= c(N_Y(S)): P_S psi = sum_y s_y P_S g_y = P_S P_{N(S)} psi (S is orthogonal to Y - N(S)).  In (10,10,x) every
event has c < 1/9 (Cor 3.2), so for S strictly inside X: c(S) = 1 - c(X - S) > (|S| - |X| + 9)/9, and
c(N) < |N|/9 for N nonempty.  A-B: |N_B(S)| > |S| - 1; C -> A: |N_A(S)| > |S| - |C| + 9; S = X is trivial (c(N(X)) = 1
forces N(X) = Y).  Zero block N_A(c) x N_B(c) (triangle-free) + perfect A-B matching + Frobenius-Koenig:
|N_A(c)| + |N_B(c)| <= 10.  For a in A: B is matched into C (Hall for S subset B as above), so the zero block
N_B(a) x N_C(a) of the 10 x |C| B-C support gives |N_B(a)| + |N_C(a)| <= |C| (Koenig: a zero r x s block with
r + s > |C| caps the matching at 10 - r + |C| - s < 10).  Slip: the claim writes "c(S) > (|S|-|X|+9)/9 for S subset of
X", false for S = X (equality); the case S = X is trivial as noted.  The statement survives probability-0 C-events
(A, B are forced positive in (10,10,x); probability-0 events only lower c(S)).
Numerics (ref_checks.py hall): c(S) <= c(N_Y(S)) and P_S psi = P_S P_N psi on 300 random subsets per ordered pair of
all 21 realizations: identity <= 1.6e-15, min slack -1.6e-15 (equality cases only).

## DEG1 -- CORRECT
Summing the edge formula <g_a|g_b> = 3<g_a|psi><psi|g_b> + 2<g_a|E|g_b> (valid on every edge, any phases) against
<g_b|psi> over R = N_Y(a): LHS = <g_a|Pi_Y psi> = <g_a|psi> (non-neighbours are orthogonal), RHS = 3<g_a|psi>c(R) +
2<g_a|E|y_R>.  R = {b}: s_a = <g_a|g_b>s_b, so <g_a|g_b> = s_a/s_b (c_a <= c_b) and 2 s_b <g_a|E g_b> = s_a(1 - 3c_b);
|<g_a|E g_b>| <= ||E g_b|| = sqrt(1-9c_b)/2 gives c_a(1-3c_b)^2 <= c_b(1-9c_b).  f(x) = x(1-9x)/(1-3x)^2 has
f' = (1-15x)/(1-3x)^3, max f(1/15) = (6/225)/(144/225) = 1/24.  Comparison 2/27 = h(1/9) for
h(f) = f(1-f)/(1+3f) (Thm 3.17's harmonic bound with the two other sector masses optimized) is right.  Consequences
u_a >= 5/8 and residual deficit <= 1/24 in a 10-context: correct.
Numerics (ref_checks.py deg1): identity on every event and neighbourhood of the 21 realizations <= 3e-15; chain
c_a(1-3c(R))^2 <= 4||E y_R||^2 holds (min slack -4e-34).  No realization has a degree-one neighbourhood of a positive
event, so the bound itself is not instantiated (min degree 2; 0 only for probability-0 events).

## PARSEVAL -- CORRECT
Q_C^A cap Q_C^B = S_C cap S_A^perp cap S_B^perp = S_C cap J (any realization).  (=>) J subset S_C gives J subset Q_C^A
with dim J = d - 19 >= |C| - 10 = dim Q_C^A (Cor 3.56, Cor 3.62), so J = Q_C^A = Q_C^B and d = |C| + 9.  (<=) dims
equal and Q_C^A = S_C cap J.  If J subset S_C: S_C = (S_C cap S) (+) J (P_J x in J subset S_C for x in S_C), dim 10,
sum f_c f_c^* = P_S Pi_C P_S = P_{S_C cap S}; <g_a|f_c> = <g_a|g_c> (g_a in S); sum alpha_c f_c = 0 iff
sum alpha_c g_c in J iff alpha_c = <g_c|j>; Ej = Pi_C j - 3j/2 = -j/2 for j in J, so 4||P_J E g_c||^2 = ||P_J g_c||^2
and 1 - 9c_c >= 1 - ||f_c||^2.  Support-2 redundancy: f_c' || f_c'' (both nonzero as c > 0) gives proportional A- and
B-overlaps, i.e. twins; for the merge, j = alpha' g' + alpha'' g'' satisfies <g|j> proportional to s'alpha' + s''alpha'' =
<psi|j> = 0, so j is orthogonal to the merged realization and the dimension drops by exactly 1.  Aligned case:
sigma_AB = 0 kills every slack term of Thm 3.53(a): m_j in S_C, p_j perp S_C, S_C subset psi + M + J, and spanning
gives L = J.  Numerics (ref_checks.py parseval): Q_Z^X cap Q_Z^Y = S_Z cap J_XY (as subspaces) in all 63 (realization,
Z) cases; E l = -l/2 on L (<= 5e-14); ||P_L g_z||^2 <= 1 - 9c_z (slack 0.258 on (10,11,29)); in the four cases with
J subset S_Z (splits of H33) the f_z form a Parseval frame of S_Z cap S (err 2e-15) and c_z <= ||f_z||^2/9 (equality
in the split context).

## NOGO -- CORRECT (as a precise statement; scope note)
Precise content: for a fixed subspace S_C and T = Pi_A Pi_B + Pi_B Pi_A, the Hermitian compression Pi_C T Pi_C with
trace 0 has an orthonormal basis of S_C with zero diagonal (Fillmore 1969 / unitary version: every trace-zero matrix is
unitarily similar to a zero-diagonal one), and by Schur-Horn every diagonal majorized by its spectrum occurs.  The
same holds for the stronger non-Hermitian per-event conditions <g_c|Pi_A Pi_B|g_c> = 0 (tr(Pi_C Pi_A Pi_B) = 0 in both
orders, Fillmore applies to any trace-zero matrix).  Scope: the statement says nothing about bases with prescribed
psi-overlaps (prescribed c_c) -- a joint constraint not covered by Fillmore; "vacuous by itself" should be read as
"the identities alone, without the zero pattern and without prescribed probabilities".
Numerics (ref_checks.py nogo): constructive Fillmore basis built for all 21 (example, Z) compressions of the 7 base
realizations: max |diagonal| <= 1.1e-15, unitarity <= 7e-16.

## Addendum 1 (11:33): probability-0 events -- only CONN is affected
In a (10,10,x) realization with probability-0 events, A and B have none (a probability-0 event in A leaves 9 positive
events, all rigid, i.e. a 9-event context after deletion, forcing >= 12 events in B by Thm 1.2), and C keeps >= 10
positive events; so deleting the probability-0 C-events gives a positive realization R0 of an open partition with the
same S_A, S_B.  Hence the (A,B) structure (Cor 3.62) and "no rigid event in A, B" (Cor 3.2) hold, and S3, the budget
4tr(Pi_C E^2) = |C| - 9 (Lemma 1.1 holds for probability-0 events too) and tr(Pi_C Pi_A Pi_B) = 0 hold for the full C.
Also dim(S_C cap S_A^perp) = |C| - 10 still (P_A restricted to S_C has rank 10, already on S_C0), and S_A cap S_C = C psi
(a 2-dim intersection would force >= 8 rigid events in A by Prop 3.61's argument).  So NT, SC, HALL, PARSEVAL remain
literally true without the positivity convention (the remarks under NT and SC are therefore only cautionary); CONN is
the one claim whose literal "any realization" fails (counterexamples above), hence its fixable-gap verdict.
Extra numerics: ref_fk.py (Koenig/Frobenius degree bound |N_l(x)| + |N_m(x)| <= |l| + |m| - nu(l,m) for every event x
and pair (l,m), nu = maximum matching of the l-m support) on all 21 realizations: 0 violations.  The twoten scripts
(split, sector, zbound, trine, kyfan, small_facts, nbhd, final_checks) were re-run: outputs reproduce the claimed numbers.
Wording note on UPWARD / entry 2(ii): "the bounds d >= |C| + 9 are attained exactly by the splits of a d = 19
(10,10,10)" must be read as "attained with equality by such splits" (conditional on a d = 19 realization); the converse
(every (10,10,11) in d = 20 is a split) is neither claimed in claims.json nor proved (entry 6 F4/D12 only says that the
case S_C cap J != 0 contains the splits).

## Addendum 2 (11:35): sharper scope of NOGO
<g|T|g> = 2c_g + <g|X'Y' + Y'X'|g> contains the probability; per event, with kappa(1-kappa) <= 1/4, the identity gives
Thm 3.53(d)'s 9c_g + r_g <= 1, a per-event inequality on (c_g, overlaps) that the trace identity alone does not give.
This does not contradict NOGO's precise content (a Fillmore basis of S_C satisfies all per-event identities, hence
these inequalities, automatically), but it shows that "impose nothing beyond tr(Pi_C T) = 0" is true for the question
"which subspaces S_C admit such a basis", not for "which probability/overlap data are allowed".  Verdict unchanged
(correct in the precise reading); the sentence "any 9 x |C| overlap or majorization argument is vacuous by itself" is
a heuristic, not a theorem.
D3 (dead-end list) spot-checked: tr(Pi_A E^2) = |A|/4 + 2 Re tr(Pi_A Pi_B Pi_C) - 9/4 for any three projectors with psi
in all spans, so Lemma 1.1 summed over a context <=> Re tr(Pi_A Pi_B Pi_C) = 0 (the trace condition): correct.

# SUMMARY TABLE (written 11:35 UTC, before the 12:40 deadline; all twelve claims refereed)

| claim | verdict | notes |
|---|---|---|
| SPLIT | correct | re-derived; 21 realizations x 3 contexts, complex a, b, errors <= 7e-15 |
| UPWARD | correct | (c) conditional on a d = 19 realization; "attained exactly" = with equality |
| MERGEQ | correct | Prop 3.13's contraction valid for any realization; multi-class contraction justified; merges tested |
| SECTOR | correct | S1-S3 re-derived incl. phase-invariant t; S3 formula <= 1.3e-13; budgets and t_i <= 1/8 hold |
| TRINE | correct | 2-line identity; tested on all kappa = 1/2 eigenspaces (<= 2e-15) |
| NT | correct | all 6 steps re-derived; random abstract models (9.7e-15) and one-line-tail identities (1e-14); holds even with probability-0 C-events |
| SC | correct | Ky Fan + NT; t = 0 rotation in the isoclinic case justified; (10,10,12) extensions correct |
| CONN | fixable-gap | literal "any realization" false with probability-0 events (rlz degenerate: 2 components, k = 1); add "positive-event"; consequence unaffected |
| HALL | correct | slip: c(S) > (|S|-|X|+9)/9 fails for S = X (trivial case); Koenig bound tested |
| DEG1 | correct | identity <= 3e-15; bound not instantiated (no degree-one neighbourhoods) |
| PARSEVAL | correct | all items re-derived; frame facts tested on the four J subset S_Z cases |
| NOGO | correct | precise reading: existence of a zero-diagonal basis of S_C (Fillmore/Schur-Horn); not a statement about prescribed probabilities |

Corrected statement for CONN: "In any realization, a pair support (X,Y) has at most dim(S_X cap S_Y) components carrying
positive probability, and every isolated vertex has probability 0. Hence, in a positive-event realization of an open
partition, every pair support involving a 10-event context is connected, in every dimension."
Referee scripts (this folder): ref_checks.py (split sector trine kyfan conn hall deg1 parseval merge nogo),
ref_tail.py, ref_nt_model.py, ref_fk.py; each runs in < 10 s with OMP_NUM_THREADS=1.

## Addendum 3 (11:37): NT step 5 stress test
Simpler form of the argument: every a in A shares a B-neighbour with at most 3 x 2 = 6 others, so D_B has minimum degree
>= 3, components have >= 4 vertices, and the cross-pair count |S|(10-|S|) <= 20 excludes |S| in {4,5}.  Random test
(scratchpad db_conn.py): 200000 random 10+10 bipartite graphs with all degrees <= 3: D_B always connected.
Referee finished 11:37 UTC; verdicts final (table above).
