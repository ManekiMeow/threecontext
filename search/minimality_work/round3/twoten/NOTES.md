# NOTES: direction TWO TEN-EVENT CONTEXTS (10,10,10), (10,10,11), (10,10,12)

Running log (newest entries at the bottom). Status tags: PROVED / COMPUTER-ASSISTED / CONJECTURE / NUMERICAL / REFUTED / DEAD END.

## Entry 0 (start)
Session started. Read CONTEXT2.md, CONTEXT3.md, exclusions/13-pair-reduction.md. Next: read 01, 02, 03, 06, RESULTS.md s3,
round2 notes (stability, d20, verify-stability).

## Entry 1: reading done; orientation
Read CONTEXT2/3, exclusions/13 (full), 01, 02, 03, 06, 07, part of 04, RESULTS s1-s3, round2 stability/d20/dim19 NOTES,
verify-stability VERDICTS, round1 third_context_result.json (T1-T7, N1, N2, dead ends).
Useful reformulation used below: a third context of a fixed realized pair (A,B) is the same as vectors y_c in
W_{N(c)} (dim |N(c)|-1 inside S = S_A+S_B, which has dim 19 for a (10,10) pair) with sum y_c y_c^* <= 1 and
<psi|sum y y^*|psi> = 1 (round-1 T5).  For a FIXED pair realization this is convex (SDP in K_R on W_R); the dual is
  min tr Z  s.t. Z >= 0 on S and <v|Z|v> >= |<psi|v>|^2 for every v in W_R, all independent R;
value < 1 iff the realized pair does not extend.  The light cone {v: Pi_A v perp Pi_B v} alone gives exactly 1 when
sigma >= 0 (trace level).  In block coordinates x = R_A alpha, y = R_B beta (alpha, beta = overlap vectors of v with
A, B; t = <psi|v>):  <x|D y> = -t^2 (this IS triangle-freeness of v), p-cost = (|D^1/2 x|^2+|D^1/2 y|^2)/2 - t^2 >= 0,
= 0 iff v in psi+M.

## Entry 2: KEY META-RESULT -- vertex splitting (status: PROVED; numerical check in split_check.py, entry 3)
LEMMA SPLIT.  Let (g_x) be a realization in C^d (any partition), u an event of context X, e a unit vector orthogonal to
C^d, a, b nonzero complex with |a|^2+|b|^2 = 1.  Replace g_u by g_u' = a g_u + b e and add g_u'' = -conj(b) g_u + conj(a) e
to X.  The result is a realization in dimension d+1 with |X| increased by one, all other contexts unchanged, all
probabilities positive (c_u' = |a|^2 c_u, c_u'' = |b|^2 c_u), u', u'' twins (same neighbourhood as u), and
E_new = E (+) (-1/2) on C^d (+) Ce.
Proof: g_u', g_u'' orthonormal and orthogonal to the rest of X (e is orthogonal to everything); g_u = conj(a) g_u' - b g_u'',
so psi stays in span(X); e = conj(b) g_u' + a g_u'' is in the span, so the new dimension is d+1; for y not adjacent to u,
<g_y|g_u'> = a<g_y|g_u> = 0 and likewise for g_u''; neighbourhoods of u', u'' equal N(u), and u', u'' are in one context,
so no triangle appears.  F_new = F + ee^* (span{g_u',g_u''} = span{g_u, e}), hence E_new = E (+) (-1/2).
LEMMA MERGE (converse; = Prop 3.14's contraction for one pair).  If two events c', c'' of a context have the same
neighbourhood, g = (s' g_c' + s'' g_c'')/sqrt(c'+c'') in place of both gives a realization with one event fewer (same other
contexts, dimension <= d).  In particular (Lemma 1.1 applied after merging) twins have c' + c'' <= 1/9.
CONSEQUENCES (all proved, immediate):
 (i)  A (10,10,10) realization in dimension d gives (10,10,11) in d+1 and (10,10,12) in d+2 (split C-events), and
      (10,11,11) in d+2 (split one B- and one C-event); a (10,10,11) one gives (10,11,11) in d+1.
      Hence  excl(10,11,11) => excl(10,10,11) => excl(10,10,10) => d_min = 20,  and  excl(10,10,12) => excl(10,10,11).
      In particular EACH of the three targets of this direction (and "a (10,10) pair forces >= 11, or >= 13, third-context
      events") already implies that no (10,10,10) realization exists in dimension 19, i.e. d_min = 20.
 (ii) The bounds d >= |C|+9 (Cor 3.56) are attained exactly by the splits of a d = 19 (10,10,10): (10,10,11) in d = 20,
      (10,10,12) in d = 21.  So "(10,10,11) in d = 20" (round-2 d20 next idea 3, claimed there to be 'not a blow-up of
      anything') DOES contain the d = 19 problem: the vertex split is the relevant operation, not the edge blow-up.
 (iii) Conversely, a (10,10,11) realization whose 11-context has two events with equal neighbourhoods merges to a
      (10,10,10) one; twins in a 10-event context would merge to a 9-event context, impossible next to a 10-event one
      (Thm 1.2).  So the genuinely new content of (10,10,11) is "C twin-free", and of (10,10,12) "C twin-free".
 (iv) n_min = 30 iff (10,10,10) is realizable, and then every open partition is realizable.
So no argument in this direction can succeed without (at least) excluding dimension 19.  Realistic goals: sub-cases,
quantitative inequalities, and structure that must hold in every (10,10,x).

## Entry 3: split_check.py (NUMERICAL CHECK of entry 2: passed)
On all 7 test realizations: split once / twice in one context / once in two contexts (complex coefficients a = 0.6,
b = 0.8i etc.) gives valid realizations (unit 1e-15, orthonormal contexts, context sums 1, 0 triangles, Lemma 1.1 to 5e-15,
dimension +1 per split, spectrum of E gains exactly one eigenvalue -1/2); merging the twin pair back restores the
original sizes and dimension (all errors <= 6e-15).  E.g. H33 split of a point gives (10,12,12) in d = 21 (an S18 pair).
Caveat noted: pair_intersection.Real rephases events by conj(phase), which makes <g|psi> = ov^2/|ov| (not |ov|) for complex
overlaps; harmless for the real test realizations, but use explicit overlaps for complex ones (done in merge()).

## Entry 4: what is new in entry 2, and corollaries via Prop 3.13 (all PROVED, elementary)
Literature check: LEMMA MERGE is a special case of Prop 3.13/3.14 (contraction of a class of events with no 3-path
x-y-z-x' between them; twins have no such path).  A "degenerate split" of an H33 point appears in exclusions/02
(with e added as a prob-0 event to keep n = 2d-7) and RESULTS calls twin-free graphs the meaningful ones; but the
consequence for the OPEN PARTITIONS (upward closure, positive probabilities) is recorded nowhere.  New corollaries:
 C1 (poset).  Realizability is upward closed under (10,10,10) < (10,10,11) < (10,10,12) and (10,10,11) < (10,11,11)
    (split = +1 event in one context, +1 dimension).  Hence
      n_min = 33  <=>  neither (10,10,12) nor (10,11,11) is realizable (in any dimension);
      n_min <= 31 <=> (10,10,11) realizable;  n_min = 30 <=> (10,10,10) realizable;  d_min = 19 <=> (10,10,10) in d = 19.
 C2 (merge-equivalences; D_X = graph on context X joining x, x' iff a 3-path x-y-z-x' through the other contexts).
      (10,10,10) realizable <=> some (10,10,11) realization has a non-edge of D_C;
      (10,10,11) realizable <=> some (10,10,12) realization has a non-edge of D_C
                            <=> some (10,11,11) realization has a non-edge of D_B or D_C;
      (10,10,10) realizable <=> some (10,10,12) realization has chi(D_C) <= 10 (two disjoint non-edges or an
                                independent triple).
    (=> : split; twins are D-non-adjacent.  <= : Prop 3.13 contraction of one (two) D-independent class(es); the
    contexts stay >= 10 so Thm 1.2 is not violated; dimension does not increase.)
 C3 (minimal counterexample).  If n_min < 33, every realization with n_min events is twin-free and has D_X complete
    for all three contexts (else contract to n_min - 1 events).  For a 10-event context this was Prop 3.13 already;
    the new part is the 11- and 12-event contexts (Prop 3.13 alone allows a star / a few missing pairs there).
 C4 (sharpness modulo d = 19).  Cor 3.56's bounds d >= 20 for (10,10,11) and d >= 21 for (10,10,12) are attained by
    single/double C-splits of a d = 19 (10,10,10); improving either by one excludes d = 19.
Status of the direction's targets in this light: every one of them implies d_min = 20; the only parts of
(10,10,11)/(10,10,12) not implied by smaller partitions are the D-complete (in particular twin-free) realizations.

## Entry 5: SECTOR LEMMA (PROVED; checked in sector_check.py and zbound_check.py on all 7 examples, errors <= 4e-15)
Notation: for contexts X != Y with third context Z, the Y-SECTOR of the pair (X,Y) is Q = Q_Y^X := S_Y cap S_X^perp.
(In the nine-block regime of a pair with a 10-context X, dim Q_Y^X = |Y| - 10; for (10,10,11): Q_C^A = C q_A, Q_C^B = C q_B.)
 (S1) For q in Q: E q = Pi_Z q - q/2.  Hence P_Q E^2 P_Q = P_Q/4, and <q|E g_z> = <q|g_z>/2 for every z in Z.
      Proof: psi in S_X gives Pq = 0; Pi_X q = 0, Pi_Y q = q, so Fq = q + Pi_Z q.  <E q'|E q> = <q'|Pi_Z|q> - <q'|Pi_Z|q>
      + <q'|q>/4.  For z in Z: <g_z|E q> = <g_z|Pi_Z q> - <g_z|q>/2 = <g_z|q>/2.
 (S2) (per-event bound)  ||P_Q g_z||^2 = 4||P_Q E g_z||^2 <= 4||E g_z||^2 = 1 - 9c_z  for every z in Z (Lemma 1.1).
      Checked: identity error <= 2.6e-15; equality attained by some z in H33 and in all three blow-ups (E g_z in Q),
      strict (min slack 0.03-0.50) in the three certified examples.
 (S3) (two sectors of one context)  Let V = Q_Y^X + Q_Y^Z, principal cosines c_i of (Q_Y^X, Q_Y^Z) with principal
      pairs (a_i, b_i), beta_i = <a_i|Pi_Z Pi_X|b_i>, t_i = c_i Re(beta_i)/(1 - c_i^2) for c_i in (0,1).  Then
          4 tr(P_V E^2) = dim V - 8 sum_i t_i  <=  4 tr(Pi_Y E^2) = |Y| - 9,      and   t_i <= 1/8 for each i.
      Proof: on span(a,b) with <a|b> = c, Ea = Pi_Z a - a/2, Eb = Pi_X b - b/2, so <Ea|Eb> = beta + c/4 (cross terms vanish
      because Pi_X a = 0 = Pi_Z b); tr(G^{-1}M) for G = [[1,c],[c,1]], M = [[1/4, beta + c/4],[conj, 1/4]] is
      (1/2 - 2c Re beta - c^2/2)/(1 - c^2).  Vectors in Q^X cap Q^Z have E v = -v/2 (contribute 1), orthogonal pairs
      contribute 2.  The budget is Lemma 1.1 summed over Y with P_V <= Pi_Y.  t_i <= 1/8: by interlacing the 2x2
      compression of 4E^2 has top eigenvalue >= <a|4E^2|a> = 1, so its trace 2 - 8 t_i >= 1.
      Equality in the budget iff E = 0 on S_Y minus (V + psi).
      Checked: (10,11,29) [Y = 29-context]: dim V = 28, nine nontrivial t_i in [0.095, 0.121], sum t_i = 1.000 exactly,
      4tr = 20 = budget (V + psi = S_C); (11,11,16): 5.952 <= 7; (11,11,14): 3.619 <= 5; blow-ups: orthogonal sectors.
 Consequences for this direction (PROVED, but soft):
  * (10,10,11): |<q_A|g_b>|^2 <= u_b := 1 - 9c_b for all b in B and |<q_B|g_a>|^2 <= u_a for all a in A;
    with q_A != q_B and phases making c = <q_A|q_B> >= 0: Re(c <q_A|Pi_B Pi_A|q_B>) >= 0 (budget 2 - 8t <= 2).
  * (10,10,12): tr(P_{Q^A} Pi_B) <= 1 and tr(P_{Q^B} Pi_A) <= 1 (sum of S2); if Q^A cap Q^B = 0 the budget forces
    t_1 + t_2 >= 1/8, so the two C-sectors cannot be orthogonal and must be 'positively correlated' through Pi_B Pi_A.
  * In a nine-block pair (X 10-context, Y), W := S_Y minus (psi + Q_Y^X) has dim 9 and 4 tr(P_W E^2) = 1 (= budget
    |Y| - 9 minus dim Q_Y^X); this is the trace-level slack identity again (no new information).

## Entry 6: smaller facts (PROVED unless stated; checks in small_facts_check.py, nbhd_check.py) and dead ends
 F1 (connectivity in every dimension).  In any realization a pair support (X,Y) has no isolated vertex and at most
    dim(S_X cap S_Y) components.  Hence in all four open partitions EVERY pair support involving a 10-event context is
    connected, in every dimension (exclusions/03 records this only in d = 19; 04 says connectivity "remains a
    dimension-19 restriction").  Proof: Thm 3.16's proof: a component (X_i,Y_i) gives v_i = sum_{X_i} s_x g_x =
    sum_{Y_i} s_y g_y (phases <g|psi> = s > 0), nonzero, pairwise orthogonal, in S_X cap S_Y; an isolated x has g_x perp
    S_Y ni psi, so c_x = 0.  Cor 3.62: S_X cap S_Y = C psi.  Checked: components <= k on all 21 pairs of the examples
    (H33 12-12 pair: 4 = 4; (10,11,29): all 1).
 F2 (Hall, routine extension of Thm 3.19).  In any (10,10,x), any d: the A-B support has a perfect matching; for
    S in C, |N_A(S)| >= |S| - (|C| - 10); every A-event has |N_B(a)| + |N_C(a)| <= |C|, every C-event has
    |N_A(c)| + |N_B(c)| <= 10 (Frobenius-Koenig on the zero block N_A(c) x N_B(c)).  Proof: Cor 3.2 (no rigid event in
    any context of (10,10,x)) gives c < 1/9 everywhere; P_S psi = P_S P_N(S) psi gives c(S) <= c(N(S)); c(S) >
    (|S| - |X| + 9)/9 for S in X.
 F3 (degree-one neighbourhoods; NEW bound).  Neighbourhood equation (from the edge formula; checked to 3e-15 on all
    examples): for every event a, other context Y, R = N_Y(a), y_R = sum_{b in R} g_b<g_b|psi>:
        2<g_a|E|y_R> = <g_a|psi>(1 - 3c(R)).
    If R = {b}: <g_a|g_b> = s_a/s_b (so c_a <= c_b) and, by |<g_a|E g_b>| <= ||E g_b|| (Lemma 1.1),
        c_a <= c_b(1-9c_b)/(1-3c_b)^2 <= 1/24   (maximum at c_b = 1/15; derivative (1-15x)/(1-3x)^3).
    The known harmonic/sector bound h gives only 2/27 for degree one.  In (10,10,x) a degree-one A-event toward B
    therefore has u_a = 1 - 9c_a >= 5/8, and the other nine A-events have total deficit sum(1/9 - c) <= 1/24.
    (Using ||E g_a|| instead reproduces c_a <= h(c(R)) = f(1-f)/(1+3f), the known sector bound; summing
    c_a(1-3f)^2/(f(1-f)) <= 4||Pi_Y E g_a||^2 over a context is the same bound, not new.)
    No example has a degree-one neighbourhood (minimum neighbourhood size 2 or 3), so only the identity is tested.
 F4 (Parseval reformulation).  J := (S_A+S_B)^perp.  J subset S_C  <=>  d = |C| + 9 and Q_C^A = Q_C^B  (then both = J).
    In general Q_C^A cap Q_C^B = S_C cap J; for (10,10,11) in d = 20: j in S_C <=> q_A || q_B.  If J subset S_C, the
    vectors f_c = P_S g_c (S = S_A+S_B) form a |C|-element Parseval frame of the 10-dim V = S_C cap S (psi in V) with the
    same A- and B-overlaps as g_c; the redundancy space is spanned by (<g_c|j>)_c, j in J.  A redundancy vector of
    support 2 makes two f_c parallel, i.e. two C-events twins, which merge (Lemma MERGE): back to d - 1.  Lemma 1.1
    for frame vectors: E j = -j/2 for j in J (J subset S_C), so 1 - 9c_c = 4||E g_c||^2 >= 4||P_J E g_c||^2 =
    ||P_J g_c||^2 = 1 - ||f_c||^2, i.e. c_c <= ||f_c||^2/9: every normalized frame vector has probability <= 1/9.
    The aligned case sigma_AB = 0 is a special case: then delta_j = pi_j = 0, so
    m_j in S_C, p_j perp S_C, S_C = psi + M + L with L = S_C cap J and, the events spanning C^d, L = J, d = |C| + 9.
 DEAD ENDS (with reasons)
  D1 Routes (1)/(3) "general frames on A and B": at full rank sum y_a y_a^* = 9 (+) Omega_A is a polar decomposition
     plus unit norms; it carries nothing beyond Lemma 1.1 and the edge formula, and the "coupled neighbourhood systems"
     on H[A u B] are exactly the neighbourhood equations of F3 for the two sides.
  D2 Route (2) per-event slack identities: <g_c|T|g_c> = 0 (T = Pi_A Pi_B + Pi_B Pi_A) for all c in C impose nothing
     beyond tr(Pi_C T) = 0: by Fillmore's theorem a trace-zero operator on S_C has an orthonormal basis with zero
     diagonal (and by Schur-Horn every diagonal majorized by the spectrum occurs), so any 9 x |C| overlap/majorization
     argument is vacuous unless it uses the zero pattern (orthogonality to non-neighbours).
  D3 An "off-diagonal" identity from sum_{A u B} ||E g||^2 = 1/2 reduces to a projector identity valid for any two
     subspaces (no content); Lemma 1.1 summed over A u B is equivalent to the slack identity (Thm 3.53).
  D4 Light cone / fixed-pair convex SDP without zero patterns gives exactly sigma >= 0 (trace level).
  D5 Covering counts (Cor 3.4 type) and uncovered-pair counting: too weak with probabilities near 1/10.
  D6 Isoclinic A-B pair (Thm 3.10 in any d): bounds c <= t/(2+t) per C-event, but no bound on |C| beyond Cor 3.56.
  D7 Aligned case sigma_AB = 0: equivalent in kind to the aligned d = 19 problem (Prop 3.12); a parameter count
     (about 100 real equations vs about 95 unknowns) is only suggestive.
  D8 The sector budget (S3) and the per-event bound (S2) are trace-level / Cauchy-Schwarz consequences of Lemma 1.1;
     they constrain but cannot exclude (all hold with room in the examples).
  D9 There is no dimension-lowering operation d = 20 -> 19 for (10,10,11) other than merging a D_C non-edge
     (Prop 3.13); twin-free D-complete realizations are the irreducible core (C3).

## Entry 7: reduction of the three targets to one (PROVED, from Entry 2)
 "Every (10,10) pair forces a third context of >= 13 events"  <=>  (10,10,12) is not realizable
 (=>: trivial; <=: a (10,10,10) or (10,10,11) realization splits (Lemma SPLIT) into a (10,10,12) one).
 So the strongest target of this direction is exactly excl(10,10,12); excl(10,10,11) and excl(10,10,10) follow, and each
 implies d_min = 20.  Order of difficulty: excl(10,10,12) => excl(10,10,11) => excl(10,10,10) <=> n_min > 30.
 Next: try to get one genuinely new constraint on twin-free (10,10,11) using the sector vectors (S1)-(S2) together with
 the zero pattern, testing every statement on (10,11,29) (its 11-context sector relative to the 10-context is 1-dim).
