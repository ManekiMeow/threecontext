# Round-4 writer log (exclusions/13 section 6, statements 3.63 onward)

Task: write the verified round-3 results (SPLIT, Lemma P / Cor P2, D20-1, Lemma T, shape lemma, Theorems A', B', P1 / M
identity, D20-8 paragraph) into exclusions/13-pair-reduction.md as a new section 6; update README row 13, RESULTS.md
(summary table, section 3.10, Files); fix the rephasing bug in search/pair_intersection.py class Real.

## 11:16 UTC  start
Read CONTEXT2/3/4. Created this folder. Next: read exclusions/13 in full, README, RESULTS.md, then sources.

## 11:25 UTC  sources read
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

## 11:35 UTC  (d) pair_intersection.py rephasing fixed
Convention in the code: ov = V^dagger psi, i.e. ov_x = <g_x|psi> (physicist's inner product, antilinear in the first
slot). Rephasing g_x -> w_x g_x gives <g_x|psi> -> conj(w_x) ov_x. Old code used w_x = conj(ov_x/|ov_x|), giving
ov_x^2/|ov_x| (complex for complex events). Fix: w_x = ov_x/|ov_x| (dropped the .conj(); comment added in the code).
Checks: `python3 search/pair_intersection.py` output before/after is byte-identical (all test realizations are real).
Scratch test (scratchpad write/phase_check.py): H33, point-C blow-up, certified (10,11,29) with every event multiplied by a
random complex phase -> after Real(): max|Im<g|psi>| <= 5e-17, <g|psi> = sqrt(c) to 5e-17, Lemma 1.1 to 2.4e-15.
