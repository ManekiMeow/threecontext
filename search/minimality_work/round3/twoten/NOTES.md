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
