# Round-4 writer log (exclusions/13 section 6, statements 3.63 onward)

Task: write the verified round-3 results (SPLIT, Lemma P / Cor P2, D20-1, Lemma T, shape lemma, Theorems A', B', P1 / M
identity, D20-8 paragraph) into exclusions/13-pair-reduction.md as a new section 6; update README row 13, RESULTS.md
(summary table, section 3.10, Files); fix the rephasing bug in search/pair_intersection.py class Real.

## 11:16 UTC  start
Read CONTEXT2/3/4. Created this folder. Next: read exclusions/13 in full, README, RESULTS.md, then sources.

## 11:20 UTC  sources read
Read exclusions/13 (full; sections 1-7, statements 3.52-3.62, 3.57, 3.58), exclusions/README, RESULTS.md (summary rows
(2),(4), sections 3.9-3.10, Files), round3/twoten/NOTES.md (SPLIT entries 2,4,7), round3/verify-d20/VERDICTS.md and
verdicts.json, round2 workflow_output.json result[2] (D20-1..D20-9 with proofs), round2/d20/NOTES.md,
round2/dim19/NOTES.md (P1 entry 2, M identity entry 3). Referee fixes to apply:
 * D20-3: consequence clause cites Cor 3.56(3),(4) AND Cor P2(c) (for (A1,A2) of (10,10,12)); "nu = 0 is (H)" only
   with (T1) (which gives (H)(iii)).
 * M identity: the cubic classification was false; extreme family f_r = (y-r)^2(y+2r), r in [1/2,2], plus
   (2-y)(1+y)^2; M (r = 1/2) unique with diagonal vanishing at rigid events; best cross-context bound 1/9.
 * D20-8 Delta/||v2|| <= 1 trivially (||v2|| = 2||X_T h|| <= 2||h|| = 1), no Lemma 3.3 needed.
 * Side finding: pair_intersection.Real rephasing (conj(phase) -> phase).
Planned numbering (reading order in new section 6, then new section 8):
 3.63 Lemma (vertex splitting), 3.64 Corollary (upward closure), 3.65 Lemma (exact pairs, = P), 3.66 Corollary (= P2),
 3.67 Proposition (blow-up reduction), 3.68 Lemma (one-line tail, = T), 3.69 Lemma (shape lemma), 3.70 Theorem (= A'),
 3.71 Theorem (= B'), 3.72 Proposition (3-path coupling and the cubic identity; in section 8) -- to be confirmed.
Next: read exclusions/01-04 for the exact statements cited (Lemma 1.1, Thm 1.2, Thm 3.1, Cor 3.2, Prop 1.10, Thm 1.6,
Thm 1.8, Lemma 3.5, Thm 3.7, Prop 3.13/3.14).

## 11:23 UTC  (d) pair_intersection.py rephasing fixed
Convention in the code: ov = V^dagger psi, i.e. ov_x = <g_x|psi> (physicist's inner product, antilinear in the first
slot). Rephasing g_x -> w_x g_x gives <g_x|psi> -> conj(w_x) ov_x. Old code used w_x = conj(ov_x/|ov_x|), giving
ov_x^2/|ov_x| (complex for complex events). Fix: w_x = ov_x/|ov_x| (dropped the .conj(); comment added in the code).
Checks: `python3 search/pair_intersection.py` output before/after is byte-identical (all test realizations are real).
Scratch test (scratchpad write/phase_check.py): H33, point-C blow-up, certified (10,11,29) with every event multiplied by a
random complex phase -> after Real(): max|Im<g|psi>| <= 5e-17, <g|psi> = sqrt(c) to 5e-17, Lemma 1.1 to 2.4e-15.

## 11:26 UTC  plan fixed; all proofs re-derived before writing
Numbering (reading order): section 6 = 3.63 Lemma (vertex splitting), 3.64 Corollary (upward closure), 3.65 Lemma
(exact pairs = D20-6), 3.66 Corollary (equality in Thm 3.53 gives an exact pair = D20-7), 3.67 Proposition (blow-up
reduction = D20-1), 3.68 Lemma (one-line tail = D20-3), 3.69 Lemma (shape lemma = D20-2), 3.70 Theorem (= D20-4),
3.71 Theorem (= D20-5); section 7 (old 6) unchanged: 3.57, Census, 3.58; section 8 (old 7): Proposition 3.72 (P1 and
the cubic identity M, corrected cubic remark) + old bullets + one D20-8 paragraph.
Re-derivations done by hand (no gap found): split/merge (orthonormality, a g_u + b e etc., E_new = E (+) (-1/2));
Lemma P (a)-(d) and the <= 32 consequence; P2 (E g_x = P_cap g_x/2 from Thm 3.53(c)); blow-up (e in S_B' cap S_C',
pair structure via shape (ii)); Lemma T steps 1-6 (row/column sign formulas, (H1)/(H2), D_X connectivity counts
s(10-s) <= 2|X|, phase/normalisation RS = 1); shape lemma trace formula <l|B_T C_T|l> = |x1|^2 + g conj(x2) z;
Thm A' tail formulas B_T C_T l = x1 e1 + g z e2, C_T B_T l = x1 e1 + g x2 c, 2 X_T E_T l = X_T l + 2 X_T Y_T l;
Thm B' (T3) computations; P1 via (F-1)(F-2) = E^2 - 1/4 + (9/4)P; M = p(G) - (9/4)ss^T, p(1+y) = y^3 - (3/4)y + 1/4;
cubic cone: extreme rays f_r (r in [1/2,2]) and (2-y)(1+y)^2 (checked: 1+y = (4/9)(2-y)(1+y)^2 + (4/9) f_{1/2});
cross bound 3r^3/((2-r)^2(1+r)) increasing (denominator derivative -3r(2-r) < 0), = 1/9 at r = 1/2.
Lemma T positivity: stated for positive realizations (as verified); new proof of Thm 3.7 via nu_X = |<l_A|l_X>|^2 < 1
(S_A cap S_X = C psi, Cor 3.56(3)).
No external file cites exclusions/13 section numbers (grep); only internal 'Section 5' (unchanged).

## 11:31 UTC  writing section 6 into exclusions/13 (statements 3.63-3.71), then sections 7/8 renumbering + 3.72
Decisions: Lemma 3.68 stated for positive realizations (as verified); Theorem 3.7 re-proof uses X = B with
nu = |<l_A|l_B>|^2 < 1 by Cor 3.56(3) (referee's version); remark nu = 0 <=> (H)(i),(ii) with q = l, (T1) => (H)(iii).
Row/column formulas written with <v|g_a>, <l|g_x> expansions (no conjugated sums).

## 11:33 UTC  section 6 (3.63-3.71) written into exclusions/13; fixed wording (intro 'exact', remark (1) of 3.68,
remark (3) restricted D_X/|N_A| claims to the blow-ups as in VERDICTS, blow-up remark after 3.70). Next: section 8
(Prop 3.72, (i-gen) bullet), headers, README, RESULTS.

## 11:44 UTC  final report

Done:
* exclusions/13-pair-reduction.md: new section 6 "Vertex splits, exact pairs and one-line tails; dimension 20" with
  Lemma 3.63 (vertex splitting), Corollary 3.64 (upward closure), Lemma 3.65 (exact pairs), Corollary 3.66 (equality case
  of Thm 3.53 is an exact pair), Proposition 3.67 (blow-up reduction), Lemma 3.68 (one-line tail, = Lemma T with the
  referee's citation fix: Cor 3.56(3),(4) and Cor 3.66(d) for (A1,A2) of (10,10,12)), Lemma 3.69 (shape lemma),
  Theorem 3.70 ((10,11,11) in d = 20, (i-gen) left open), Theorem 3.71 ((10,10,11), (10,10,10) in d = 20).
  Old sections 6, 7 are now 7, 8. Section 8 starts with Proposition 3.72 (P1 + M identity, corrected cubic remark:
  extreme rays (y - r)^2 (y + 2r), r in [1/2, 2], and (2 - y)(1 + y)^2; best cross bound 1/9 at r = 1/2) and ends with
  an unnumbered (i-gen) bullet (D20-8). Header statements line and computation-file list updated.
* Also corrected the closing sentence of section 4 (it claimed C psi for every pair with a 10-event context in all four
  open partitions; for the two 10-event contexts of (10,10,12) this needs Cor 3.62 or 3.66(d)) -- same issue as the
  referee's citation fix for Lemma T.
* Replaced the double-struck C (which I had typed) by plain C, the file's convention.
* exclusions/README.md row 13; RESULTS.md summary rows (2) and (4), section 3.10 code line, bullets for 3.63-3.71 after
  3.62 and for 3.72 after Conjecture 3.58, routes bullet ((i-gen)), Files entry for search/minimality_work/ (rounds 1-4,
  split_check.py, verify-d20 scripts).
* search/pair_intersection.py: rephasing in class Real fixed (ov/|ov| instead of its conjugate); output unchanged on
  the real test realizations (byte-identical), complex phases now give <g|psi> = sqrt(c) to 5e-17.
Gaps: none found; every proof re-derived by hand. Numerical claims in the text are taken from the logs
(verify_P/D1/T/P1M/D8 .log, split_check.py) and re-read before citing.
Note: one read-only `git show HEAD:...` was used once to compare characters with the committed file (no git writes).
§3.9 of RESULTS.md left unchanged.
