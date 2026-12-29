# Round 2, direction d20: (10,11,11), (11,11,11), (10,10,11) in dimension 20

Running log (newest entries at the bottom). Files of this direction: this folder only.

## 2026-12-23 entry 0: setup
Read CONTEXT2.md, exclusions/13, 01, 02, RESULTS.md sections 1-3. Test realizations: search/pair_intersection.py
(h33, blowup("point-C"/"point-B"/"B-C"), certified("10_11_29"/"11_11_16"/"11_11_14")).

## entry 1: orientation (status: observations, proofs short)
* (11,11,11) in d = 20 is extremal (n = 2d - 7), so Proposition 1.7 applies: sectors (x,y,z) = (1,1,1), i.e.
  S_X cap S_Y = span(psi, q_XY) for every pair. So k = 3 (step (a) of the brief) is IMPOSSIBLE there for free;
  Theorem 3.53 is not needed. Step (a) is moot.
* (10,11,11), d = 20, notation A (10), B, C (11), W = psi^perp (dim 19), A' = Pi_A - P etc. (ranks 9, 10, 10).
  Exact dimension counts: A' (+) B' = W and A' (+) C' = W (direct sums), B' cap C' = Cq, B' + C' = W.
  Pair (A,B): blocks + A-sector = 9, blocks + B-sector = 10, no cap, no joint complement; Theorem 3.53 => blocks in {8,9}.
  Pair (B,C): cap Cq, blocks + B-sector = blocks + C-sector = 9; blocks in {8,9}.
* SHAPE LEMMA (proved): if some pair has 8 blocks, Theorem 3.53 forces kappa = 1/2 and the third context contains every
  m_j and is orthogonal to every p_j, so the 8 blocks are common trines of all three projections. Hence either
  (i) W = (8 common trine planes) (+) T with T of dim 3, A_T = line l, B_T, C_T planes, B_T cap C_T = Cq,
      tr(A_T B_T C_T) = tr(A_T C_T B_T) = 0; or
  (ii) no common trine decomposition; then every pair has exactly 9 blocks (B-sector l_B = B' cap A'^perp,
      C-sector l_C = C' cap A'^perp, (B,C): 9 blocks + cap q, no sectors).
  Coordinates for (i): q = e1, B_T = span(e1,e2), C_T = span(e1, c), c = g e2 + h e3 (g >= 0, h > 0, g^2+h^2 = 1),
  l = x1 e1 + x2 e2 + x3 e3, constraint |x1|^2 + g^2|x2|^2 + g h conj(x2) x3 = 0.
  Sub-cases: (i-BC) g = 0 (then x1 = 0); (i-AB) l = e3 (l perp S_B); (i-AC) l perp C_T; (i-gen) x1 != 0.
* All linear (trace) identities in shape (ii) reduce to Theorem 3.53(a) + rank counts (checked by hand): Lemma 1.4's
  slack identity in any decomposition = 4 x (slack identity of Thm 3.53) + rank identity. No new info at the
  projection level; any proof must use the pointwise orthogonality pattern.

## entry 2: shape (i) with l perp q is impossible (status: PROVED, formulas checked numerically on blow-ups)
Setting: positive (10,11,11) realization in d = 20, shape (i): psi + 8 common trines + 3-dim tail T,
A_T = C l, B_T, C_T planes, B_T cap C_T = C q. For a in A: g_a = s_a psi + tau_a + lam_a l (lam_a = <l|g_a>,
|lam_a|^2 = 1 - 9c_a). For X in {B, C}: v1 := P_{X_T} l, v2 := 2 P_{X_T} E l = v1 + 2 P_{X_T} Y_T l (Y = other one),
nu_X := ||v1||^2, phi_x := <v2|g_x>.
FORMULAS (proved; checked to 1e-15 on blow-ups point-C/point-B, script check_shape_i.py):
 (E) edge formula: G_ax = <g_a|g_x> = 3 s_a s_x + conj(lam_a) phi_x on A-X edges (E g = E_T t, triangle-free).
 (Gram) G_AX G_AX^* = I/4 + (3/4) s s^T + (nu_X - 1/4) conj(lam) lam^T  (Pi_A Pi_X Pi_A = P + Tr_A/4 + nu_X l l*;
        uses <l|X_T E_T|l> = nu_X/2 because tr(A_T X_T Y_T) = 0).
 (row) 3 c_a (1 - 3 f_X(a)) = |lam_a|^2 (nu_X - sum_{x in N_X(a)} |phi_x|^2)   [expand psi and v2 in X].
 (col) 3 c_x (1 - 3 f_A(x)) = <g_x|v2><v1|g_x> - |phi_x|^2 sum_{a in N_A(x)} |lam_a|^2   [expand psi and l in A].
 If v2 = v1 (iff Y_T l perp X_T) both right sides are >= 0, so f_X(a) <= 1/3 and f_A(x) <= 1/3.
LEMMA (connectivity). Suppose v2 = v1 for X. Then (H1) |N_A(x)| <= 3 for x in X (4 A-events weigh >= 1/3, = only if
 they hold all A-deficit, but A has >= 8 deficient events by Thm 3.1); (H2) |N_X(a)| <= 4, and = 4 forces
 delta_X(N_X(a)) >= 1/9 (X has deficit 2/9 and no rigid events, Cor 3.2). Let D_X = graph on A, a ~ a' iff
 N_X(a), N_X(a') disjoint. Then D_X is connected: a component S with |S| <= 5 has |S|(10-|S|) <= 22 cross pairs
 (each x covers <= 2), so |S| <= 3; each a in S shares X-neighbours with >= 7 others, so |N_X(a)| = 4; |S| = 1 is
 impossible (2*4 = 8 < 9); |S| >= 2 contains a D_X-edge a, a' whose disjoint 4-sets carry deficit >= 2/9, leaving
 3 rigid X-events (Cor 3.2 contradiction).
CONTRADICTION. On D_X-edges (Gram) gives conj(r_a) r_a' = -K, r = lam/s, K = 3/(4 nu_X - 1) (nu_X = 1/4 impossible:
 D_X would be empty). nu_X > 1/4: D_X bipartite, r = R eta on one side, -S eta on the other, RS = K; with
 sum c r = <psi|l> = 0 and sum c |r|^2 = 1 one gets RS = 1, so nu_X = 1, l in S_X: contradiction.
 nu_X < 1/4: all r_a have one phase, sum c_a r_a != 0: contradiction.
WHEN v2 = v1: B_T C_T l = x1 e1 + z g e2 (z = <c|l>), C_T B_T l = x1 e1 + x2 g c. Constraint |x1|^2 + g conj(x2) z = 0.
 So x1 = 0 (l perp q) <=> (g = 0 or x2 = 0 or z = 0) and then v2 = v1 holds for X = B or X = C (or both).
THEOREM A. In a positive (10,11,11) realization in d = 20 of shape (i), the A-tail line l is not orthogonal to the
 cap q (sub-cases (i-BC), (i-AB), (i-AC) excluded). Remaining: (i-gen), x1 = <q|l> != 0 (then g, x2, z != 0, and
 the tail can be taken real: x1, x2 > 0, z = -x1^2/(g x2) < 0; also x1^2 <= 1/8 from Thm 3.53 for (B,C)).

## entry 3: (10,10,11) and (10,10,10) in d = 20, shape (i) excluded (status: PROVED)
Same machinery (row/column/Gram formulas only need: 8 common trines, context A with a one-line tail l).
* (10,10,11), d = 20, contexts A1, A2 (10), C (11): if a pair has 8 blocks the 8 blocks are common trines
  (Thm 3.53, independent of slack) and the tail T is 3-dim with A1_T = C l1, A2_T = C l2, C_T a plane.
  Triangle condition on T: <l1|l2><l2|C_T|l1> = 0.
  - l1 perp l2  => for A = A1, X = C: v2 = C_T l1 + 2<l2|l1> C_T l2 = v1.
  - <l2|C_T|l1> = 0 => for A = A1, X = A2: v2 = 2<l2|E_T l1> l2 = (<l2|l1> + 2<l2|C_T|l1>) l2 = v1.
  Hypotheses of the connectivity lemma hold (Cor 3.2: no rigid events at all in (10,10,11); for X = A2 both sides
  are 10-event contexts and the Theorem 3.7 count applies: |S|(10-|S|) <= 20 => |S| <= 2, then 2*3 < 8).
  nu_X < 1 because S_A1 cap S_X = C psi. => contradiction.
  THEOREM B. A positive (10,10,11) realization in d = 20 has shape (ii): every pair of contexts has exactly 9
  principal-angle blocks (A1-A2: 9 blocks + 1-dim joint complement; Ai-C: 9 blocks + 1-dim C-sector).
* (10,10,10) in d = 20 (not in this direction, for the record): tail = three lines with zero triple product, some pair
  l_i perp l_j, and for A = A_i, X = A_k: v2 = v1. Same contradiction. So (10,10,10) in d = 20 also has shape (ii).

## entry 4: KEY META-OBSERVATION: the (10,11,11)/d=20 target is at least as hard as d_min = 20 (status: PROVED)
Proposition 1.10 (edge blow-up) applied to a B-C edge of a hypothetical positive (10,10,10) realization in d = 19
gives a positive (10,11,11) realization in d = 20 (two twin pairs, new direction e = q in S_B cap S_C, e perp S_A).
Hence: "no positive (10,11,11) realization in d = 20"  ==>  "no (10,10,10) realization in d = 19"  ==>  d_min = 20.
So excluding (10,11,11) in d = 20 is AT LEAST AS HARD as the main open problem; in particular the sub-case
"q perp S_A" of shape (ii) contains all such blow-ups and cannot be closed without settling d = 19.
Consistency check: blow-ups of d = 19 shape (i) land in (10,11,11) shape (i) with l perp q, which Theorem A excludes
(Theorem A extends Theorem 3.7). Blow-ups cannot produce (i-gen) (there x1 = <q|l> != 0).
By contrast (10,10,11) in d = 20 and (11,11,11) in d = 20 are not blow-ups of anything (a blow-up would come from a
29- or 31-event realization in d = 19, impossible by Corollary 1.3 / Theorem 1.6).

## entry 5: verification of entries 2-4 after a context reset + unified statement (LEMMA T)
Re-derived entries 2-4 line by line (edge/row/column/Gram formulas, connectivity counts, Theorem 3.1 / Cor 3.2 inputs,
Prop 1.10 construction is general: any edge of any realization, positivity preserved). All correct.
LEMMA T (one-line tail; PROVED). Positive realization, |A| = 10, other contexts X, Y with |X|, |Y| <= 11. Assume
 (T1) E maps S_A into a line: E g = <l|g> h for all g in S_A (l unit in S_A - psi); then ||h|| = 1/2, |<l|g_a>|^2 = 1-9c_a;
 (T2) Pi_A Pi_X Pi_A = P + (1/4)(Pi_A - P - l l*) + nu l l*;
 (T3) Pi_X (2h - l) = 0   ("v2 = v1").
 Then nu = 1, i.e. l in S_X, so S_A cap S_X != C psi.  [In all partitions below 33, Cor 3.56 says S_A cap S_X = C psi,
 so (T1)-(T3) cannot hold there.]
 Proof = entry 2 verbatim (edge formula from (T1) + triangle-freeness; row/col signs from (T3); (H1),(H2) from
 Theorem 3.1 (A: <= 2 rigid; X: <= 1 rigid since |A| = 10); D_X connected; Gram (T2) + normalisation).
 For |X| = 10 the count is s(10-s) <= 20 => s <= 2 and 2*3 < 8.
 Special cases: (a) Theorem A and Theorem B above; (b) Theorem 3.7 (d = 19 shape (i)) INCLUDING its endpoints:
 there E_T = l_A l_A* - 1/2 on the 2-dim tail, 2h = l_A, so (T3) holds for X = B and X = C, nu = u^2 < 1;
 (c) nu = 0 is hypothesis (H)(i)-(ii) of Lemma 3.54 (q = l), and Lemma T then re-proves |W| >= 12 for positive
 realizations with the other contexts <= 11 (different proof: connectivity + phases instead of AG(2,3) counting).
 Consistency with test examples: in the blow-ups (10,12,13) the 10-event context satisfies (T1)-(T3) with X = 12-context
 (nu = 0, but |X| = 12 > 11: lemma not applicable) and with X = 13-context (nu = 1: conclusion holds). H33 and the
 certified examples have no 10-event context with a one-line E-image. So no test example contradicts Lemma T.

## entry 6: NEW: 1/3-pairs; Theorem 3.55 extended to |X| = 11 and |Z| = 11 (status: PROVED, checked numerically)
LEMMA P (1/3-pairs). Positive realization, contexts X, Z with f_Z(x) = 1/3 for all x in X and f_X(z) = 1/3 for all
 z in Z. Then sum_z c_z |N_X(z)| = sum_x f_Z(x) = |X|/3 (and symmetrically sum_x c_x |N_Z(x)| = |Z|/3). Every z has
 |N_X(z)| >= 3 (mass 1/3, each c <= 1/9), with equality iff N_X(z) is three rigid events. Hence if |X| <= 11 the
 c-weighted average of |N_X(z)| is < 4, some z has three rigid X-neighbours, X contains >= 3 rigid events, and by
 Theorem 3.1 BOTH other contexts have >= 12 events.  Proof: double counting, nothing else.
COROLLARY P2. Let |X| <= |Y|, k = dim(S_X cap S_Y) = |X| - 8 (equality in Thm 3.53(b)), Z the third context.
 (X, Z) is a 1/3-pair: Thm 3.53(c) gives S_X = psi + cap + 8 trine lines u_j, F = 2 on cap (Pi_Z perp cap), so
 E g_x = (1/2) P_cap g_x perp S_Z, the edge formula is exact (G_xz = 3 s_x s_z on edges), and expanding psi in Z
 resp. in X gives f_Z(x) = 1/3, f_X(z) = 1/3 (this is step 1-2 of Lemma 3.54). Hence:
 (a) |X| <= 11  =>  |Y| >= 12 and |Z| >= 12  (and X has >= 3 rigid events);
 (b) |Z| <= 11  =>  |X| >= 12 (and Z has >= 3 rigid events);
 (c) any two contexts with at most 11 events each have dim(S_X cap S_Y) <= min(|X|,|Y|) - 9;
 (d) in particular in (11,11,11) in EVERY dimension each pair meets in dimension <= 2 (step (a) of the brief, now for
     all d, not only for the extremal d = 20 where Prop 1.7 gives it), and for ANY two 11-event contexts (whatever the
     third, e.g. (11,11,14), (11,11,16)) dim(S_X cap S_Y) <= 2.
 (a),(b) contain the inequalities of Theorem 3.55 (|X| = 10 => |Z| >= 12; |Z| = 10 => |X| >= 12) with a much shorter
 proof (no AG(2,3) counting; but Thm 3.55(a)'s equality description is not recovered) and also reprove Cor 3.56.
CHECKS (check_onethird.py): every equality pair of H33 and of the three blow-ups is a 1/3-pair to 2e-15; the identity
 sum_z c_z |N_X(z)| = |X|/3 holds (3, 4, 10/3, 13/3 as predicted); whenever |X| or |Z| <= 11 the predicted three rigid
 events and the degree-3 event exist (e.g. blow-up (10,13) pair: X = 10-context has 8 rigid events, min deg 3, |Y| = 13,
 |Z| = 12). Certified examples: no equality pairs (k = 1), all (11,11) pairs have k = 1 <= 2. No counterexample.

## entry 7: general form of Lemma P (exact pairs) -- unifies Thm 1.8, Lemma 3.54, Thm 3.55 (inequality parts)
LEMMA P (exact pairs; PROVED). Let X, Z be two contexts with Pi_Z E Pi_X = 0 (equivalently E S_X perp S_Z; the
 condition is symmetric in X, Z). Let X+, Z+ be the events of positive probability. Then
  (1) the edge formula is exact: <g_x|g_z> = 3 s_x s_z on every X-Z edge;
  (2) f_Z(x) = 1/3 for x in X+, f_X(z) = 1/3 for z in Z+ (expand psi in Z, resp. in X);
  (3) sum_{z in Z} c_z |N_{X+}(z)| = sum_{x in X+} f_Z(x) = |X+|/3, and |N_{X+}(z)| >= 3 for z in Z+, with equality
      iff the three neighbours are rigid;
  (4) hence if |X+| <= 11, X contains three rigid events and (Theorem 3.1) both other contexts have >= 12 events of
      positive probability; symmetrically if |Z+| <= 11.
 One-sided variant: (3)-(4) only need f_Z(x) <= 1/3 on X+ and f_X(z) >= 1/3 on Z+.
 Instances: (a) Thm 3.53 equality case (E g_x = P_cap g_x / 2 perp S_Z) -> Corollary P2 of entry 6;
 (b) Lemma 3.54 needs only its (H)(ii) (E g_a perp S_W) for the inequality |W| >= 12;
 (c) Theorem 1.8 (extremal, 10-event context C with Q_BC = 0: E S_C = Q_AC perp S_B) -> |B| >= 12 (and |A| >= 12);
 (d) in every positive realization with n <= 32 events, Pi_Z E Pi_X != 0 for every pair of contexts.
 Checks (check_exactpairs.py): in all 7 test realizations the pairs with ||Pi_Z E Pi_X|| < 1e-9 are exactly the
 1/3-pairs ((9,12) of H33, (10,12) of both point blow-ups, (9,13) of the B-C blow-up); identity (3) holds to 6e-15;
 the smaller side always has >= 3 rigid events and the other two contexts >= 12. Other pairs: norm 0.15-0.5.
 Stability: |f_Z(x) - 1/3| <= (2/3) ||Pi_Z E Pi_X|| sqrt(f_Z(x)/c_x); turning a small norm into "three near-rigid
 events" needs an explicit near-rigid Theorem 3.1, which is not available (the repository's epsilon is non-explicit).

## entry 8: small corrections
* Lemma T does not need |Y| <= 11: A has <= 2 rigid events as soon as |X| <= 11 (three rigid events force >= 12 in
  EACH other context), and X has <= 1 rigid event because |A| = 10. So Lemma T: |A| = 10, |X| <= 11, Y arbitrary.
* Erratum for exclusions/13 section 6 ("Spectral moments"): the spectrum {2, (3/2)^18} does NOT satisfy
  sum f(f-3/2)^2 = (n-27)/4 = 5/4 at n = 32 (it gives 1/2; and sum f(f-1)(f-2) = -6.75, not -6). A correct example
  satisfying all three moments (sum f = 29, sum f(f-3/2)^2 = 5/4, sum f(f-1)(f-2) = 6 Re tr(A'B'C') = -6) is
  {1, 2, 2, (3/2)^16} (it is the F-spectrum of a shape-(i) tail with s = nu_B + nu_C + g^2 = 1). Conclusion of the
  remark unchanged. (checked with numpy)
* (i-gen) partial facts (PROVED, but they do not close the case): real tail; v2_B = sqrt(nu_B) v1hat + 2 x1 sqrt(nu_B)/x2 * w
  (w = B-sector of (A,B)), Delta_B := ||v2_B||^2 - nu_B = 4x1^2 + 4 g^2 z^2, Delta_C = 4x1^2 + 4 g^2 x2^2;
  ||v2_X||^2 <= 1 (E-budget Lemma 3.3); for t in B_T: 1 - 9c_b = u^2 + w^2 + 2 eps u w, eps = 4 x1 nu_B / x2 <= 1;
  for every a: f_X(a) <= (2c_a + Delta_X(1-9c_a)) / (6c_a + Delta_X(1-9c_a))  [Cauchy-Schwarz on M(N^c) w_a = diag(2,Delta) w_a];
  and 3c_a(2 - 3(f_B(a) + f_C(a))) = |lam_a|^2 (1/2 + <l|E|l> - 4||Q_a h||^2), Q_a = projector on span N_B(a) (+) span N_C(a),
  so f_B(a) + f_C(a) <= 2/3 whenever nu_B + nu_C >= 1.  Numerically (igen_tail.py, 718 admissible tails) F_T has
  eigenvalues in [1, 4/3], [1.43, 2], [2, 2.24], ||v2|| <= 1, eps <= 1: no contradiction at the level of the tail.

## entry 9: FINAL REPORT (direction d20)
SUMMARY. The headline target "exclude (10,11,11) in d = 20" is at least as hard as d_min = 20: the edge blow-up of
any (10,10,10) realization in d = 19 is a positive (10,11,11) realization in d = 20 (claim D20-1). What was proved:
(i) a general one-line-tail lemma (Lemma T) that excludes every shape-(i) configuration in which some context X
satisfies 2 Pi_X h = Pi_X l; it re-proves Theorem 3.7 including its endpoints, excludes (10,11,11) shape (i) with
l perp q (Theorem A) and all of shape (i) for (10,10,11) and (10,10,10) in d = 20 (Theorem B);
(ii) a short "exact pair" lemma (Lemma P): if Pi_Z E Pi_X = 0, then both directions have neighbourhood mass 1/3 and
the c-weighted average degree is |X|/3. So a side with <= 11 events has three rigid events and both other contexts
have >= 12. This unifies the inequality parts of Theorem 1.8, Lemma 3.54 and Theorem 3.55 and extends Theorem 3.55 to
11-event contexts: two contexts with <= 11 events each meet in dimension <= min - 9. In particular all pairs of any
(11,11,11) realization, in every dimension, meet in dimension <= 2 (step (a) of the brief).
Open: (10,11,11) shape (i-gen) (x1 = <q|l> != 0) and shape (ii); (10,10,11) shape (ii); (11,11,11) in d = 20.
CLAIMS (ids as in the structured output):
 D20-1 blow-up reduction (proved) ................................. entry 4
 D20-2 shape lemma for (10,11,11), d = 20 (proved) ................ entry 1
 D20-3 Lemma T, one-line tail (proved; checked on blow-ups) ....... entries 2, 5, 8
 D20-4 Theorem A: (10,11,11) d=20 shape (i) needs <q|l> != 0 (proved) .. entry 2
 D20-5 Theorem B: (10,10,11) (and (10,10,10)) in d = 20 have shape (ii) (proved) .. entry 3
 D20-6 Lemma P, exact pairs / 1/3-pairs (proved; checked) ........ entries 6, 7
 D20-7 Corollary P2: k <= min-9 for two contexts <= 11; (11,11,11) pairs k <= 2 in all d; Thm 3.55 extended (proved) .. entry 6
 D20-8 (i-gen) partial identities (proved; do not close the case) .. entry 8
 D20-9 erratum to exclusions/13 section 6 spectral example (checked) .. entry 8
DEAD ENDS: trace identities (= Thm 3.53(a) + ranks); per-event identities in shape (i) (automatic from tail geometry);
 sign arguments in (i-gen) (||v2||^2 > nu); one-sided Lemma P in (11,11,11) (all f <= 1/3 only gives weighted average
 degree < 4); "un-blowing" when q perp S_A (no twins forced); spanning-pair statement (as hard as d = 19); explicit
 stability of Lemma P (needs explicit near-rigid Theorem 3.1).
NEXT IDEAS: see structured output.
FILES: NOTES.md, check_shape_i.py, check_lemmaT.py, check_onethird.py, check_exactpairs.py, igen_tail.py (this folder).

## entry 10: cleaner restatement of Theorem A (checked against the block bookkeeping)
In shape (i) the block count of a pair is 8 + (blocks inside T): (A,B) has 8 blocks iff l perp B_T (x1 = x2 = 0),
(A,C) iff l perp C_T (x1 = z = 0), (B,C) iff e2 perp c (g = 0). Since x1^2 = -g x2 z, "x1 = 0" is EXACTLY "some pair
has 8 blocks". Together with the shape lemma (8 blocks in a pair => 8 common trines) Theorem A reads:
 THEOREM A'. In a positive (10,11,11) realization in d = 20 every pair of contexts has exactly nine blocks
 ((A,B): 9 + B-sector; (A,C): 9 + C-sector; (B,C): 9 + cap q). If 8 common trine planes exist at all, then
 <q|l> != 0, g, x2, z != 0 and every tail quantity can be taken real (case (i-gen), open).
 THEOREM B'. In a positive (10,10,11) realization in d = 20 there are no 8 common trine planes and every pair has
 exactly nine blocks ((A1,A2): 9 + 1-dim joint complement; (Ai,C): 9 + C-sector).
The d = 19 blow-ups land in A' with q = l_B = l_C perp S_A (consistent).
