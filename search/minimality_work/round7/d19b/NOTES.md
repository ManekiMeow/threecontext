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

## entry 3 (06:53): three proved statements (proofs in the final report) and checks
* DEG1-KF [PROVED]: d = 19, N_B(a) = {b}, U' = A' cap w_a^perp, delta = 2c_a/(1-c_a).  With the (B,C) blocks (k_j,p_j,m_j):
  tr(P_U'E^2) = sum_j (1/2+k_j)^2 <p_j|P_U'|p_j> + (1/2-k_j)^2 <m_j|P_U'|m_j> = delta, hence (Ky Fan) the eight smallest
  (k_j - 1/2)^2 sum to <= delta <= 1/12, sum_j <p_j|P_U'|p_j> <= 4 delta, (1/2-k_j)^2 <m_j|P_U'|m_j> <= delta.
* DEG1-LINE [PROVED]: E g_x = -(s_a s_x/(1-c_a)) E g_a + E v_x (v_x = P_U' g_x, sum |E v_x|^2 = delta) for x in A9;
  T_ax = 2 s_a s_x/(1-c_a) + <E g_a|E v_x>; Re T_ax <= 0 for at most one x in A9.
* DEG1-COL [PROVED]: c_b - c_a - m[3c_b - c_a(1-3c_b)/(1-c_a)] = 2 s_b Re<E P_U' psi_M|g_b> (M = N_A(b) - a, m = m(M));
  |N_A(b)| = 2 => c_a > rho_* c_b, rho_* = (86 - 8 sqrt 70)/81 = 0.23540, and c_b < 0.0981.
* check_deg1.py / check_deg1.log: 40 synthetic d = 19 models with a degree-one basis choice (block identity 7e-13,
  decompositions <= 4e-15, Ky Fan gap >= 0), column identity on 1598 (event, context) pairs of 21 test realizations (3e-15).

## entry 4 (06:58): KF19 (general form, any event) and its check
The Ky Fan step does not need degree one: for ANY event x of a context X (d = 19), Lambda_8(YZ) <= 2c_x/(1-c_x)
(Prop 3.83(e)'s computation holds for every event of a 10-event context); subset version for T subset X.
check_kf19.py / .log: projection model of exclusions/03 (E^2 = 1/36 on W, all c = 1/10; Lemma 1.1 holds there):
tr(P_U'E^2) = 2c/(1-c) to 4e-16; equality Lambda_8 = 2/9 for the partner pair with cosines 1/3, strict (0.174) for the
others; |T| = 3 version: equality to 3e-16.
* Attempted chain (degree one => near-trine planes => E on B' near rank one along w^_b => c_b small): the errors are of
  the same order as the effect (theta >= 4 delta, zeta/q ~ 8 c_b), so it closes nothing; recorded as a dead end.
