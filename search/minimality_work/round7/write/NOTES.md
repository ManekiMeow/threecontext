# Round 7 writer log

Start: Fri Dec 25 06:29:22 UTC 2026. Deadline (120 min): 08:29 UTC.

Plan: TASK 0 (proofread 3.84-3.88 and the Section 9 bullet on Pi_Z E + E Pi_Z against round 5 sources; add "x <= 12" to the RESULTS.md bullet of 3.82), then TASK 1 (round-6 results as 3.89 onward at the end of Section 7, groups (1)-(4) in order), then the header / README / RESULTS.md updates.

## TASK 0 (06:29-06:55 UTC)
- Read CONTEXT2-7, exclusions/13 in full, exclusions/README.md, RESULTS.md 3.9/3.10 and Files, and the round-6 writer log.
- Compared 3.84-3.88 and the Section 9 bullet (Pi_Z E + E Pi_Z) with round5_results.json (statements, proofs,
  corrected statements in verify:*) and the three round-5 VERDICTS (via the JSON verdicts). Re-derived by hand:
  3.84(b) one-line forms, (d) edge formula, (e) Delta(g) term by term (tau = 3 alpha^2/(8 beta), gamma, delta), (f) the
  reality step (v_1, w_C, imaginary part (sqrt3/2) alpha (t + k) Im(xi conj(omega))); 3.85 deficit count; 3.86(a)-(g)
  incl. u_y forms, Gram entry, kernel rows, COL/ROW (corrected (b)), rho_5..rho_9 (49/15, 25/3, 24 at U = 1/5, 120 at
  U = 6/11), phases incl. the sign -(3/4) eps s s', E-form on R, local identity; 3.87(a)-(d); 3.88 U(1..8) =
  1,3,4,4,5,4,4,2, (c) thresholds, (d) Gram values, (e) 16/9, (h) 88/15, (i) 153/20 and the m = 7 coverage counts;
  Section 9 bullet (operator identity and the reduction to ||Pi_Z g||^2 - 3c - 4||Pi_Z E g||^2). ref_half8.log confirms
  "degrees 4 and 5" (one (10,13) pair has max degree 5).
- Result: no transcription error found in 3.84-3.88 or the Section 9 bullet. No change to exclusions/13 in TASK 0.
- CHANGE: RESULTS.md, bullet of Proposition 3.82: "In (10,10,x):" -> "In (10,10,x), x ≤ 12:".

## Correction to the TASK 0 heading (06:41 UTC)
The time range "06:29-06:55 UTC" in the TASK 0 heading above was an estimate written in advance; TASK 0 actually
ended at about 06:33 UTC (a `date -u` at 06:32:31 UTC was the last check before TASK 1 started).

## TASK 1 start (06:41 UTC; date -u at 06:34:51 UTC)
Read for group (1)-(4): round6_results.json (attack:rank2, attack:seven2, attack:d19, attack:connect8, all verify:*),
round6/verify-*/VERDICTS.md (rank2, seven2, d19, connect8 final verdicts). Plan: groups in the order of the task, statements
from 3.89 on, inserted after the Checks paragraph of Theorem 3.88 and before "**Open questions.**".
Renamings planned (clashes with the file's notation):
* round-6 D_x (row defect of x against a context) -> Δ_Y(g_x), the Δ(g) of (RI) in the proof of Proposition 3.84(e)
  with Z replaced by Y (clash: D_X is the graph of Section 7, D the operator Π_Y − Π_Z);
* P_XY (pair defect) -> Δ_XY (P with subscripts is a projector in this file);
* M_XY = Σ_{x~y} c_xc_y -> m_XY (M_X is Π_AΠ_XΠ_A in Propositions 3.87-3.88);
* Y_X := Π_WΠ_XΠ_W − Π_W/4 − (3/4)P -> Θ_WX (Y_XY are overlap matrices, Y a context);
* S0 = Π_Y + Π_Z − 1 -> S, as in the proof of Lemma 3.74(b);
* "kappa" of connect8 (= 2√ν_Z τ_Y) -> χ, as in Proposition 3.86; y_b of seven2/rank2 -> ω_b as in Proposition 3.84(c);
* Z of R6-Z9 (the 10 × 10 matrix Y_XY − Y_XWY_WY) -> Ξ (Z is a context);
* the graph Z of S2-ZDISC -> the graph 𝒵_B;
* context K of R6-FAR -> Y (K is 3/(4ν − 1) in Proposition 3.84(c)); T_K, F_b, X_bb' of R6-MIN -> T_K kept as T_V, see below.
