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
