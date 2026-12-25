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

## TASK 1 progress (06:53 UTC; the "06:41" in the two headings above should read 06:37, the time of the date -u that
## preceded them)
* Group (1) written (inserted after the Checks paragraph of Theorem 3.88, before "**Open questions.**"):
  - Proposition 3.89 = RK2-HALF (a) + RK2-DUAL (b); the operator Θ_WX (round-6 Y_X) and the graph D_X on any W are
    defined in a short paragraph before 3.89.
  - Proposition 3.90 = RK2-DEG+ (a) + RK2-D5 (b).
  - Proposition 3.91 = S2-BUDGET (a)-(f) + S2-DEG34 (g); (f) summed over c_x > 0 (the referee's wording nit applied);
    (a) cited as (RI) of the proof of Proposition 3.84(e) plus the Section 9 bullet (= SEV-GD).
  - Proposition 3.92 = R6-ORDFORM (a) + R6-ORD (b, computer-assisted) + R6-GOOD8 (c)-(e, computer-assisted); the
    certificate matrix is called Q (round-6 S), the operator Π_Y + Π_Z − 1 is S as in Lemma 3.74.
  - Proposition 3.93 = R6-FAR (a), (b) with the referee's fix (R = X and S = Y impossible; r ≤ 9 in the count) + R6-PINT
    (c), (d). Context K of R6-FAR renamed Y.
  - Theorem 3.94 = R6-MIN (the d = 19 consequence goes to group 3). Renamed: g = f_B + f_C -> G_x, X_bb' -> ξ_vv',
    nu_K -> ψ_V^x, b in K -> v in V, h = Eg_x written out. Scalar inequality re-evaluated (mpmath): 1/5 − 3.871e-4 at
    c = 1/326 (n = 10), 1/11 − 4.186e-4 at c = 1/1050 (n = 11), and c = 1/325 fails, as in the referee's report.
* Group (2) written:
  - Proposition 3.95 = RK2-ID (a)-(f) + RK2-RED (g); renamed M_X -> Λ_X, T -> T_L, G -> G_L.
  - Proposition 3.96 = RK2-POLAR (a)-(c) + RK2-56 (d)-(g); "kappa" = P_UΠ_BP_L renamed Υ (clash with κ_j, κ_X);
    Z_ab -> Q_ab; ρ_a kept (local, defined in the statement).
  - Proposition 3.97 = S2-SHAPE (a)-(d) + S2-ZDISC (e, citation fixed: ν_BC < 1 from Proposition 3.84(b)) + S2-SPARSE
    (f; the garbled step (iv) rewritten with the referee's correction: a second clique costs ≥ 1 + D; strictness of the
    budget for K < 0 from ν_BC > 0) + S2-DEG-C (g), (h); referee's stronger ν_* only in a remark. Graph Z -> 𝒵_B;
    P_XY -> Δ_XY; D(g) -> Δ_B(g).
  - Lemma 3.98 = RK2-TAIL3 (with 0.54, proved by the referee in interval arithmetic) + RK2-TAIL2 + RK2-TAILSUM; the tail
    number "D" renamed ϑ (ϑ(V, V') = tr|P_V P_V' P_V − P_V/4|).
  - Theorem 3.99 = RK2-DEG3 (a) + RK2-D5C (b) + RK2-DEF (c) in the referee's version (def > 0.28, deficit > 0.0577,
    sum ≥ 0.52 without rounding caveat, (iii) unchanged).

## TASK 1 progress (07:10 UTC)
* Group (3) written: Proposition 3.100 = R6-MIN for d = 19 (a; degree-one events 1/326 < c ≤ 1/25 with Proposition
  3.83(b)) + R6-Z9 (b), (c) with the fixed side remark (now a remark after the proof: the global identity of Section 9
  gives (b) when (S_X + S_Z)^⊥ = 0; converse fails in d = 20) + R6-SIG (d). Renamed: matrix Z -> Ξ (clash with the
  context Z); the ordering (X, Y; W) -> (X, Y; Z) (W = ψ^⊥ in Section 7); S = B' + C' − 1 kept (same S as in Lemma 3.74).
  Checked by hand: the trace identity of (d) (tr S²/2 = tr E²/2 − t_A + 9/4, tr(S R_A) = 2t_A − 9 on W).
* Group (4) written: Proposition 3.101 = C8-TWO + C8-S (a), C8-RPM (b), C8-UNC (c), C8-NEG (d), C8-BUDGET (e, proved
  directly from Proposition 3.86(d)), C8-TS (f), C8-KAPPA (g, with the referee's fix: equality for BOTH contexts iff
  d = 20; the d = 21 counterexample for one context is in a remark). Proposition 3.102 = C8-RAYS (a), (b) + C8-WIDE (c)
  + C8-COVER (d) + C8-RIGID (e); C8-RAYS(c) and C8-CONN only as a remark. Theorem 3.103 = C8-FIFTY. Proposition 3.104 =
  C8-PMSUM (a) + C8-THREE (b), hypotheses stated; C8-PM-AUTO (refuted and strengthened by the referee) as a remark.
  C8-PAIR (conjecture) only in the Open questions; C8-CERT (numerical, partly contradicted by the referee) left out.
  Renamed: kappa_X (scalar) -> χ_X (κ_X is the vector of Proposition 3.75, κ_j the cosines); chi(r) of C8-FIFTY/PMSUM/
  THREE -> ϰ(r) (clash with χ_X); a = 1/4 − nu -> η (a denotes events); the vectors (a, -b, -e) of C8-THREE ->
  (ρ_1, −ρ_2, −ρ_3); t = −tau -> t_0; P (projector in C8-KAPPA) -> Q (P = ψψ†); K (C8-RAYS/WIDE) -> K_X.
  Checked: C8-THREE identity RHS − LHS = 3f³G (sympy, 0 residual); the C8-FIFTY one-variable inequalities at 4001 points
  (minima 0.00214 and 0.00273) and constants 4.6046, 42.404, 1.0101, 0.4391, 0.5976 (mpmath).
* Group (1) context renaming: in Proposition 3.89(b) and the paragraph before it the context pair (W, X) was renamed
  (X, Y) (W = ψ^⊥ in Section 7), and K_X = ker E ∩ X' renamed U_X (K is used for 3/(4ν − 1)).
* Theorem 3.99(c) restated in the form the referee verified: "def(A,B) > 0.28 and def(B,A) > 0.28, or def(A,C) > 0.28,
  or def(B,C) > 0.28".
* Updated: exclusions/13 header (statement list), computation-file list (two round-6 bullets), Section 7 intro list (four
  bullets), folder paragraph (round 6), Open questions (seven planes with Theorem 3.99; eight planes with 3.101–3.104 and
  the C8-PAIR conjecture; rank two with n_t ∈ {5, 6} and the RK2-56DEG conjecture; dimension 19 constraints; (10,10,12)
  not covered by Theorem 3.94); exclusions/README.md row 13 (topic and statements); RESULTS.md rows (2), (4), §3.10
  header, bullets 3.89–3.104 (after 3.88, before 3.57), the Open bullet, Files (round 6 clause).

## Proofreading and polish (07:11-07:18 UTC)
* Re-derived while proofreading: Proposition 3.95 (all parts), 3.96 (a)-(g) incl. the q² minimum 19/12 − 2√(13/24) and
  the mixed case bound 0.5702, 3.97 (e)-(h) incl. the component costs, Lemma 3.98's dual (*) and the form of Λ,
  Theorem 3.99 (a)-(c) arithmetic (0.28, 0.0577 > 1/18, 0.52, 0.226), Proposition 3.100 (b)-(d), and all of 3.101-3.104.
  No gap found.
* Small fixes: Proposition 3.100 now assumes positivity explicitly ("events of probability 0 can be deleted first",
  as in the proof of Corollary 3.64); local vector x in 3.96(c) renamed ξ; conj() notation removed; overlong lines
  reflowed; the maximum in 3.101(a) phrased as a double-root condition.
* RESULTS.md bullets 3.89-3.104 re-read and corrected (3.98(b) applies to ϑ(A_R, B_R) only; 3.100(d) equality only if E
  commutes with A'; 3.95 case list; 3.97 hypothesis "every C-event has at most three B-neighbours").
* Started (07:18, background, scratchpad only, nothing written in the repo): re-run of the referee's interval-arithmetic
  program verify-rank2/ref_bb_iv.cpp (compiled with g++ -O2 -ffp-contract=off in the scratchpad) for Lemma 3.98:
  θ = 7/12 and 0.54 (all sign types), the three implications of (b), and the sum bounds 1.83/1.86.

## Interval re-run finished (07:24 UTC)
ref_bb_iv.cpp (referee's program, compiled in the scratchpad /tmp/claude-0/s/787916103361/scratchpad/bbiv/, nothing
written in the repo) proved again, with exactly the box counts of verify-rank2/ref_bb_iv.log:
  mode 3 θ = 7/12, target 1.1656: (p,p) 116, (r,p) 536, (r,r) 414162 boxes (8.7 s);
  mode 3 θ = 0.54, target 1.0799: (p,p) 130, (r,p) 804, (r,r) 11191562 boxes (270 s);
  mode 2 (Lemma 3.98(b)): 3/4 -> 0.58, 2/3 -> 0.70, 7/12 -> 0.745, types (p,p) and (r,p): all proved;
  mode S (Lemma 3.98(c)): 1.83 for (p,p), (p,m), (m,m), (r,p), (r,m); 1.86 for (r,r) (5170978 boxes, 143 s).
  ((p,r), (m,p), (m,r) follow by exchanging A_R and B_R, as in the referee's log.)
A sentence saying so was added to the Checks of Lemma 3.98. The first-person sentences in the Checks of 3.103 and 3.104
were rephrased ("when this was written up (round 7)").
Also fixed: the path of rlz.py in the Checks of 3.101 (it is search/minimality_work/round3/verify-d20/rlz.py); all 87
backticked file names in the new block were checked to exist.

## End (07:25 UTC; deadline 08:29)
All four groups of TASK 1 are written (Propositions 3.89-3.93, Theorem 3.94, Propositions 3.95-3.97, Lemma 3.98,
Theorem 3.99, Propositions 3.100-3.102, Theorem 3.103, Proposition 3.104), with all the listed updates. Nothing is
left undone. No real gap was found, so no statement was dropped for that reason. Left out on purpose (not verified
mathematics): C8-CERT (numerical; the referee found a sampled point where the reported certificate fails), R6-NUM and
S2-NUM (numerical guidance), R6-REF1 (a refutation of a strengthening that is not used), C8-CONN (dead end; its content
is the remark after Proposition 3.102). Conjectures C8-PAIR and RK2-56DEG appear only in the Open questions; RK2-NUM
only in the remark after Lemma 3.98. No git command was run.
