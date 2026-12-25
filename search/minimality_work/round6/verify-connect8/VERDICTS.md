# Referee verdicts, direction connect8 (round 6)

Start: Thu Dec 24 19:18:29 UTC 2026. Deadline: 20:08:29 UTC (50 minutes).
Referee works independently of the attack agent. Verdicts are appended as they are reached.

Read: CONTEXT2-6, exclusions/13 (3.54, 3.56, 3.68-3.71, 3.73-3.76), exclusions/01 (Lemma 1.1, Thm 1.2, 3.1), exclusions/03
(Cor 3.2), connect8/NOTES.md. No claim carries the prefix R5-, so the list to referee is the C8-* claims.

## First pass (written 19:22 UTC): analytic re-derivation, numerics still to come. PRELIMINARY verdicts
- C8-RAYS: re-derived completely, every step holds (T2 -> y_a^* M y_a'; frame Delta = diag(9,1); Gram criterion (*); S >= 1/2;
  Theorem 3.1 for two disjoint edges; triangle; edge range -7 <= K <= 9; star bound). PRELIM correct.
- C8-RPM: re-derived, correct (both forms).
- C8-TWO: (F), (C1), M = (1+sqrt(1+F^2))/6 re-derived, correct.
- C8-KAPPA: the inequalities are correct. The clause "equalities if and only if d = 20" is NOT proved and false for one context at the
  level of the tail geometry: equality for Y holds iff yh_2 in span(l, yh_1, zh_1), which also happens with dim R = 4 (d = 21).
  (The agent says so itself in its CAUTION.) PRELIM fixable-gap.
- C8-COVER, C8-WIDE, C8-RIGID, C8-BUDGET, C8-TS, C8-UNC, C8-NEG, C8-S: re-derived, correct.
- C8-FIFTY: all steps re-derived by hand (Radon, V <= 9 sqrt2 in both cases, b(m,m) minimum, n = 3 steps (i), (ii)); no error found.
  The parenthesis "(so H8 ...)" is inaccurate if the third context has >= 12 events, but the proof does not use its size.
- C8-PMSUM, C8-THREE (conditional): re-derived, correct (polynomial identity 3 f^3 G recomputed by hand).

## Session 2 (continuation after interruption)
Start: Fri Dec 25 04:28:27 UTC 2026. Deadline for this session: 05:18:27 UTC (50 minutes of working time).
The first-pass entries above are PRELIMINARY (no numerics had been recorded). This session re-derives every claim again and runs the numerics; the
final verdicts are those written below.

### S2.1 Hand re-derivation of all proofs (independent of the first pass; numerics follow)
Citations checked in exclusions/13, 01, 03: Lemma 1.1, Thm 3.1, Cor 3.2, Lemma 3.54/3.68, Lemma 3.74(c),(d), Prop 3.75(a)-(g), Thm 3.76(b),(c),
Prop 3.86 (= round-5 EP-TAIL/EP-YGRAM/EP-COLROW) all exist and say what is used.  No claim carries the prefix R5-.
- C8-RAYS, C8-WIDE, C8-COVER, C8-RIGID, C8-S, C8-NEG, C8-UNC, C8-TS, C8-BUDGET, C8-TWO, C8-RPM: every step re-derived, no gap.
- C8-FIFTY: re-derived in full (affine form b, Radon point, V <= 9 sqrt2 in both cases z >= 2z_J and z < 2z_J, b(m,m) minimum, shifted form with
  A' in [0.24+p/2, 0.27], steps (i), (ii)): no gap.  The size of the third context is not used.
- C8-PMSUM, C8-THREE (conditional): re-derived in full, incl. RHS-LHS = 3 f^3 G by hand: no gap.
- C8-KAPPA: inequalities correct; "equalities iff d = 20" is NOT proved: for one context equality means zh_1 in span(l,yh_1,yh_2), possible with
  dim R = 4.  Explicit d = 21 tail to be tested below.

### S2.2 FINAL: C8-KAPPA = FIXABLE-GAP  (s2_tail.py, logs/s2/s2_tail.log)
The three inequalities are correct (re-derived; 180 random complex tails d = 20,21,22 in the full projector model, excess <= 1.4e-14; equality at d = 20).
The clause "the first two inequalities are equalities if and only if d = 20" is false for ONE context at the level of the tail geometry.
Exact counterexample (d = 21): nu_Y = 1/2, nu_Z = 1/4, tau_Y^2 = 1/2, tau_Z^2 = 1/12, <yh_2|zh_2> = cos-part of w; Gram matrix of (l,yh1,yh2,zh1,zh2) has
rank 4 (exact), all of (T1), (T2), |El| = 1/2, tr(Pi_A Pi_Y Pi_Z) = 0 hold; kappa_Y^2 = 1/2 = bound_Y while kappa_Z^2 = 1/6 < 2/3 = bound_Z.
Reason: equality for Y <=> zh_1 in span(l, yh_1, yh_2), which leaves zh_2 free.  FIX: "for d = 20 both are equalities, for Y and for Z; conversely equality
for BOTH contexts forces d = 20" (from yh_1 in span(l,zh_1,zh_2) and <zh_2|yh_1> = tau_Z > 0, zh_2 lies in span(l,Y_R), so dim R = 3).
Only the inequality is used elsewhere (C8-FIFTY consequence), so nothing else is affected.
Also: the inequality needs no H8: for any vector, |Pi_X Pi_X' l|^2 <= nu_X'(1-nu_X-nu_X')/(1-nu_X), since Pi_X Pi_X' l is orthogonal to l and Pi_X l.

### S2.3 New test realizations (referee's own; they remove the "vacuous / untested" caveats of the attack log)
(i) s2_mix.py: convex mixtures of blow-ups of H33 at one point u on a common triangle-free support: genuine GHZ realizations, |A| = 10 (8 rigid + twins u',u''),
rank one, eight common trine planes, 0 < nu < 1 (70 cases), kappa = 0.  All unconditional event-level lemmas hold (errors <= 3.5e-14), C8-UNC tested non-vacuously.
(ii) s2_tw.py: TWISTED SPLITS.  To each vertex p of a set S of H33-vertices attach a unit vector m_p orthogonal to C^20 with m_p _|_ m_q whenever p,q lie in one
context or p !~ q, and replace g_p by a g_p + b m_p, -conj(b) g_p + conj(a) m_p.  Always a GHZ realization; S cap A = {u} gives |A| = 10, r = 1, n_t = 8, l = m_u,
nu_X = sum_{p in S_X}|<m_p|m_u>|^2, kappa_X != 0 in general; complete separation |<m_u|m_c>|^2 = 1/12 on the four X-lines through u gives a genuine D_X-EDGE u'u''.
Results (logs/s2/s2_mix.log, logs/s2/s2_tw.log; 59 realizations, 118 (A,X) pairs, |X| = 12..18): 89 pairs with 0 < nu < 1, 68 with kappa^2 > 1e-3 (max 0.70),
19 genuine D_X-edges (all at nu_X = 1/3, K = 9), 152 uncovered non-adjacent A-X pairs, 66 negative edges.  Every lemma below holds, excess <= 5e-15.

### S2.4 FINAL verdicts (proof re-derived by hand + event-level test on the new realizations)
- C8-RAYS: CORRECT.  Also tested on 19 genuine D_X-edges (|conj(r)r'+K| <= 1.6e-13).  The threshold nu_X = 1/3 is attained by a genuine realization ((10,16,*),
  twins u',u''), where p = q = 1 gives equality 64 = (1-K)^2 at K = 9.  Remark: Theorem 3.76(c) already gives "both D_Y, D_Z disconnected" in H8; the
  new content of (c) is the structural reason.
- C8-RPM: CORRECT (both forms; 13848 + 11514 ordered (pair,event) instances with nu in [0,1], kappa != 0, complex overlaps; excess <= 1.3e-14).
- C8-TWO: CORRECT ((F), (C1), 1/12, 1/33).
- C8-COVER, C8-WIDE, C8-S: CORRECT (counting/algebra re-derived; root 2K/(9+K), K = 9/7 <=> nu = 5/6 exact in ref_exact.py).
- C8-RIGID: CORRECT (general part sum_{N_X(a)} c_x = 1/3, sum u_x = m-3 and isolation of rigid a checked on 944+848 cases).
- C8-BUDGET: CORRECT (identity and inequality, now with kappa_X^2 up to 0.70: 1811 events).
- C8-TS: CORRECT (2563 disjoint X-pairs with kappa != 0, excess <= 1.7e-16).
- C8-UNC: CORRECT; the attack log's caveat "numerically untested" is removed (152 uncovered pairs, 3 s_a s_x up to 0.09 and more, error 1.3e-15).
- C8-NEG: CORRECT (66 + 79 negative edges).

### S2.5 FINAL verdicts for the main and the conditional claims (04:42 UTC)
- C8-FIFTY: CORRECT.  Every step re-derived by hand.  Exact re-certification in three ways: agent's interval arithmetic rerun (min 0.00212, 0.00271); Sturm
  sequences over Q (ref_exact.py); exact Fractions (s2_extra.py): the n >= 4 inequality is a quadratic with negative discriminant (vertex p = 0.01285), the
  n = 3 inequality a cubic whose four Bernstein coefficients on [0,1/50] are all > 0.  Lemma V <= 9 sqrt2: algebra exact; adversarial maximum 12.7178 < 12.7279
  (approached for u_1 -> 1, so the constant is sharp).  Independent SLSQP adversary (RPM for all pairs, complex C1, (F), sum u <= 1): at omega = 1/50 the
  largest c_x is 0.09058 (n = 4) < 1/11.  Remark "cannot pass 1/48" confirmed: at omega = 0.0209 an admissible event with c = 1/11, n = 4 exists (violation 1e-11),
  at 0.0207 none was found.  Remarks: (a) the proof never uses the size of the third context, so the bound omega_X > 1/50 holds for every 11-event X; the
  parenthesis "(so H8)" is only needed for "both orders" and for max(nu_Y,nu_Z) > 1/250 as stated.  (b) The consequence uses only the inequality of C8-KAPPA.
- C8-PMSUM (conditional): CORRECT.  Adversary: max of (12c-1)(1/4-nu)-|phi|^2 is 0 up to 2e-14 for n = 3,4,5 (485 optima; equality attained at n = 4, so the per-event
  inequality is sharp).  On genuine realizations it holds at 2850+1041+878 events, but there c_x <= 1/12, so this tests little.
- C8-THREE (conditional): CORRECT; identity RHS-LHS = 3f^3 G by hand and sympy.  The bound 5/12 is sharp: three equal r with f = r/3 give c > 1/12 for nu > 5/12.

### S2.6 FINAL: C8-PM-AUTO (status "refuted"): the refutation is CORRECT and can be strengthened (s2_pm.py, logs/s2/s2_pm.log)
Agent's four nu = 1 cases reproduced (2 negative overlaps, 8-9 violating pairs, excess up to 0.36).  Stronger: twisted split of H33 at u and ONE X-line v through u with
<m_u|m_v> = t gives genuine realizations (10,12,13) with nu_X = t^2; for t = 0.5, 0.3, 0.1, 0.03, 0.01 (nu_X down to 1e-4) there is a negative A-X overlap and (PM) is
violated at 2-3 pairs.  So positivity of overlaps / (PM) fails for arbitrarily small nu_X > 0, also inside nu_X < 1/4 where C8-PMSUM would use it.

### S2.7 Claims outside the mandate (numerical, conjecture, dead end): spot checks only
- C8-CERT (numerical): UNVERIFIABLE as an existence statement.  The averaging implication is right (sum_x c_x alpha^2 = nu, sum_x c_x beta^2 = kappa^2,
  sum_x c_x alpha beta = 0).  Attack on the reported p with an independent parametrisation (s2_cert.py): (.2,.2) minimum 2.998 and (.02,.02) minimum 2.9999, so these
  survive.  At (nu_X,nu_X') = (.15,.05) the reported p = (.0055, 2.2783, 2.9754) is NOT a certificate: the admissible event n = 4, r = (-.284,-.284,-.284, 10.43),
  f = 3.217, c = .0137 (C1, (PM), U = .950 <= 1, frame bound all hold, recomputed by hand) gives 2.30 < 3.  Rescaling p by 3/2.3036 gives p1+p2 = 2.974 < 3, so
  existence at this point is not refuted, but the margin is 0.03, not 0.72.
- C8-PAIR (conjecture): UNVERIFIABLE, no proof and no counterexample.  The partial statement (true for nu+kappa^2 <= 1/50) is right also at pair level: summing
  G o conj(K) = 0 over a row gives 9c_a+|lam_a|^2 = 1, over a column 9c_x+|a_x|^2+|b_x|^2+4 sqrt(nu) kappa conj(a_x)b_x = 1, and (F) follows since nu+kappa^2 <= 1.
- C8-CONN (dead end): CORRECT as a consequence of C8-RAYS.  Since Theorem 3.76(c) already says that D_Y and D_Z are disconnected in H8, the point is that for
  nu_X <= 1/2 the pair structure itself forces D_X to be disconnected, so connectivity cannot supply the contradiction there.

## FINAL SUMMARY TABLE (session 2)
| claim | claimed status | verdict | note |
|---|---|---|---|
| C8-RAYS | proved | correct | 68 genuine D_X-edges tested, all at nu_X = 1/3, K = 9 (threshold attained, |X| >= 16) |
| C8-FIFTY | proved | correct | exact certificates in three ways; size of the third context not used |
| C8-RPM | proved | correct | 60294 ordered instances, excess <= 1.3e-14 |
| C8-TWO | proved | correct | (F), (C1) on 7769 events; no test event has n_x <= 2 |
| C8-KAPPA | proved | fixable-gap | inequalities correct; "iff d = 20" false for one context (exact d = 21 tail) |
| C8-COVER | proved | correct | counting |
| C8-WIDE | proved | correct | algebra |
| C8-RIGID | proved | correct | general part on 4176 cases |
| C8-BUDGET | proved | correct | 7769 events, kappa^2 up to 0.94 |
| C8-TS | proved | correct | 10525 disjoint X-pairs |
| C8-UNC | proved | correct | 551 uncovered pairs (was untested) |
| C8-NEG | proved | correct | 301 negative edges, u_a+u_x >= 0.749 |
| C8-S | proved | correct | counting |
| C8-PMSUM | proved, conditional | correct | per-event inequality sharp at n = 4 |
| C8-THREE | proved, conditional | correct | 5/12 is sharp |
| C8-PM-AUTO | refuted | correct (refutation), strengthened | (PM) fails for arbitrarily small nu_X > 0 |
| C8-CERT | numerical | unverifiable | reported p at (.15,.05) violated by an admissible event |
| C8-PAIR | conjecture | unverifiable | partial statement correct |
| C8-CONN | dead end | correct | consequence of C8-RAYS |

Event-level tests above: 261 genuine GHZ realizations (s2_mix.py seed 1, s2_tw.py seeds 1 and 7), 522 (A,X) pairs, 389 with 0 < nu_X < 1, 236 with kappa_X^2 > 1e-3.
Limits: no H8 realization is known, so no test is on an H8 object; every test event has c_x <= 1/12, so the statements about larger c_x (C8-FIFTY, C8-PMSUM, C8-THREE)
were tested only by constrained optimisation of abstract events.
Scripts: s2_tail.py, s2_mix.py, s2_tw.py, s2_extra.py, s2_pm.py, s2_cert.py, ref_exact.py, ref_events.py, ref_adversary.py; logs in logs/ and logs/s2/.

Raw output of background runs, appended without interpretation:
```
== s2_cert
nu=0.20 nu'=0.20 p1+p2=2.115 runs 917: min over n: {3: 5.2371, 4: 2.998, 5: 3.441, 6: 8.923} ; overall 2.9980 at n=4 r=[-0.869 -0.869 -0.869  2.102] f=1.321 c=0.07864
nu=0.15 nu'=0.05 p1+p2=2.284 runs 434: min over n: {2: 8.024, 3: 3.1174, 4: 2.3036, 5: 4.9348} ; overall 2.3036 at n=4 r=[-0.284 -0.284 -0.284 10.43 ] f=3.217 c=0.01371
nu=0.02 nu'=0.02 p1+p2=2.428 runs 627: min over n: {3: 3.4495, 4: 2.9999} ; overall 2.9999 at n=4 r=[-3.104 -0.464 -0.464  1.904] f=0.427 c=0.08922
nu=0.20 nu'=0.10 p1+p2=1.774 runs 1022: min over n: {3: 4.1946, 4: 2.872, 5: 3.6784} ; overall 2.8720 at n=4 r=[-0.85  -0.85  -0.85   2.404] f=1.294 c=0.07338
nu=0.03 nu'=0.01 p1+p2=2.316 runs 800: min over n: {3: 3.5397, 4: 2.9999} ; overall 2.9999 at n=4 r=[-4.67  -0.339 -0.339  1.4  ] f=0.299 c=0.08625
nu=0.10 nu'=0.02 p1+p2=2.187 runs 523: min over n: {3: 3.0001, 4: 3.0} ; overall 3.0000 at n=4 r=[-0.759 -0.759 -0.759  4.614] f=0.455 c=0.09418
== pair11_seed2001
nz 11 runs 1382 solutions 0 best nonzero residuals [0.00012891 0.00012891 0.00012891 0.00012891 0.00012891 0.00012891
 0.00012891 0.00012891]
solutions with all c > 1e-6: 0
== pair11cx_seed2002
complex nz 11 runs 610 solutions 0 best residuals [0.00012893 0.00012894 0.00012894 0.00012894 0.00012894 0.00012894]
```
End of session 2: Fri Dec 25 04:46:00 UTC 2026
