# NOTES d19b (round 7, direction d19b: dimension 19)

Start: 2026-12-25 06:29:25 UTC
Deadline: 2026-12-25 07:39:25 UTC (70 min working time)

## Log
- 06:29-06:33 read CONTEXT2-7, round6/d19/NOTES.md, verify-d19/VERDICTS.md, exclusions/13 Props 3.82-3.85.

## entry 1 (06:34): first observations for a degree-one event in d = 19 (to be proved/checked)
Setting: d = 19, a in A, N_B(a) = {b}; w_a = g_a - s_a psi, U' = A' cap w_a^perp (8-dim), delta := 2c_a/(1-c_a) <= 1/12.
(O1) On A' = C w^_a (+) U' (w^_a = w_a/|w_a|): ||E w^_a||^2 = (1-9c_a)/(4(1-c_a)), tr(P_U' E^2) = delta (Prop 3.83(e)):
     E on S_A is "near rank one" with line w^_a.
(O2) (Ky Fan) N := B' + C' - 1/2 on W has eigenvalues 1/2 +- kappa_j(BC); for v in U' (subset A'), E v = N v.  So
     sum of the 8 smallest (kappa_j(BC) - 1/2)^2 <= tr(P_U' N^2) = delta = 2c_a/(1-c_a) <= 1/12.
(O3) Rayleigh: e_a^T M e_a with M = Gram of Pi_A Pi_B Pi_A in the A-basis: w^_a has <w^_a|B'|w^_a> = q :=
     c_a(1-c_b)/(c_b(1-c_a)); so min_j kappa_j(AB)^2 <= q.

## entry 2 (06:47): exploration summary (dead ends and the near-trine picture)
* R6-MIN route for the window (idea 1): DEAD END quantitatively.  The margin of the R6-MIN aggregated inequality is
  12/n - 1 = 1/5 (n = 10), but at eps = 9c_a = 9/25 its LINEAR terms alone ((23/24)eps = 0.345) exceed it, and the
  t-term (t = tr P9 E, |t| up to ~4 sqrt(c_a) = 0.8, coefficient ~1) is far larger.  Degree one does not shrink the
  E-budget on span(A9) materially: tr(P9 E^2) = 9c_a/4 in general, of which 2c_a/(1-c_a) sits on the 8-dim U'
  (Prop 3.83(e)).  So closing the window needs a genuinely global argument, not a refinement of R6-MIN.
* Local identities at a and b all reduce to known ones (Lemma 1.1, edge formula, <w_a|B'C'|w_a> = -c_a, triple identity):
  checked by hand, no new information (list in final report).
* Picture: a degree-one event makes E near rank one on S_A with line w^_a = w_a/|w_a| (E w^_a has norm^2
  (1-9c_a)/(4(1-c_a)), the 8-dim complement U' only tr E^2 = 2c_a/(1-c_a)); by Ky Fan the pair (B, C) has eight
  cosines near 1/2 and U' lies near span(m_1..m_8) (blocks of (B, C)) when the ninth cosine deviates: a perturbation
  of the eight-trine shape (i) of Lemma 3.5 on the A-side; but w^_a may carry up to ~1/4 of its weight on p_1..p_8, so
  the configuration is NOT close to shape (i) in general.
