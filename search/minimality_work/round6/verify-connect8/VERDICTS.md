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
