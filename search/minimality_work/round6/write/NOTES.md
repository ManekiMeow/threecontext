# Round 6 writer log

Start: Thu Dec 24 17:51:04 UTC 2026. Deadline (90 minutes of working time): 19:21 UTC.

Task 0: proofread Section 7 (3.73-3.83) of exclusions/13-pair-reduction.md against round-4 sources.
Task 1: write round-5 results as 3.84 onward at the end of Section 7; SEV-GD bullet in Section 9;
update Section 7 intro and 'Open questions', header 'Statements' line, computation-file list,
exclusions/README.md row 13, RESULTS.md rows (2),(4), section 3.10, 'Open' bullet, Files section.

## Progress
- (approx.) Read CONTEXT2-6, exclusions/13 in full (Sections 1-9), exclusions/README.md, RESULTS.md §3.10, rows (2),(4), Files.
  Read round5_results.json attack:seven and verify:seven. Next: seven/NOTES.md, verify-seven/VERDICTS.md, then the
  eightplanes and aligned2 material, then Task 0 (proofreading Section 7 against round-4 sources).
- (approx.) Read all round-5 sources: round5_results.json (attack:seven/eightplanes/aligned2 and verify:*), seven/NOTES.md,
  eightplanes/NOTES.md, aligned2/NOTES.md, verify-*/VERDICTS.md. All round-5 claims verified except: SEV-BC1 fixable gap
  (scope x in {10,11,12}; nu_BC in (0,1) from (S2)); EP-COLROW fixable gap (drop the clause 'sign step cannot hold';
  column sign undecided); EP-PHASE(c) notation (t = R-component P_R g); EP-DEGPHI add psi(9) = 120, n_y <= 9;
  EP-TAIL frame-form wording; AL2-ZB precision; AL2-1111-CLASS notation T_z = |tau_z|^2; EP-8 conjecture (open question only);
  SEV-ROW remark replaced. Next: Task 0 proofreading.
- 18:01 (date -u; the two earlier time stamps were estimates, replaced by 'approx.') TASK 0 (proofreading Section 7, 3.73-3.83, against round4_results.json statements and corrected statements,
  verify-*/VERDICTS.md, verify-twoten/claims.json). Checked: SECTOR (S1)-(S3) incl. the t_i formula; BLOCK-L1; R3-F6,
  TRINE, RK1-TRIPLE; RK1-ID (a)-(f) (row and column formulas re-derived: the written forms lam-bar<kappa|g_a> and
  phi-bar<v1|g_x> are the conjugates of the source forms, equal since real); RK1-CHAR corrected (block
  [[nu_Y, conj(k_Y)/2],[k_Y/2, 1/4]] in basis (l, m), multiplicity >= 8, 9 iff nu_Y = 1/4); RK1-8 (b)-(e); GP8; RK1-7
  (S1)-(S10) with the corrected Z-signs; RK1-SPLIT; SC (t formula re-derived via Lemma 3.73(c) with Y = C, X = A, Z = B);
  R3-AL-CALC, AL-FORMS (F2) corrected, AL-POS, GEN-3PATH, AL-SPERNER-YZ, AL-DEG2; R3-AL3, R3-U3, AL-NI (recomputed
  F_Y = 0.259710, 3c_- = 0.259833, 33c_-^2 = 0.24755, B_Y <= 0.181505, F_Z = 0.310978, 4c_- = 0.31161, 9c_-^2 = 0.05462,
  B_Z <= 0.035245: all as written); AL-ISO-INT; CONN corrected; HALL; HALL-H; R3-DEG1 corrected; DEG1-COUNT; DEG1-E
  (exact form 2c/(1-c) is the referee's sharpening, verify-dim19 line 101/185); D19-DEG1.
  ONE CHANGE: Proposition 3.82(b) said "(10,10,x)" without the source's restriction x in {10,11,12} (HALL in
  verify-twoten/claims.json); its proof cites Corollary 3.2, which is stated for x <= 12. Added "x <= 12".
  No other transcription error found.

## Resumed session
- Resumed 18:35 UTC (Thu Dec 24 2026) after an external pause (usage limit). About 15 minutes of working time were used
  before the pause, so the binding deadline (90 minutes of working time) is now 19:50 UTC.
  State found: Task 0 done (one change); Task 1 not started in the files.
- 18:45 (approx.) Re-read CONTEXT2-6, exclusions/13 in full, all round-5 sources (results JSON, NOTES, VERDICTS), README, RESULTS rows
  (2), (4), 3.9 pair-level bullet, 3.10, Files. PLAN for Task 1 (inserted after Proposition 3.83, before 'Open questions'):
   3.84 Proposition (half cosines; the pair (B, C) of the seven-plane case)  <- SEV-HALF8 (a), SEV-BC1 (b, x in {10,11,12},
        nu_BC in (0,1) from Prop 3.78(b),(f)), SEV-BC3 + refinement (c), SEV-EDGE (d), SEV-ROW (e, corrected remark), SEV-R19 (f)
   3.85 Corollary (a B-C degree >= 4)                                       <- SEV-DEG (x <= 12)
   3.86 Proposition (eight planes in (10,11,11): the tail)                  <- EP-TAIL, YGRAM, KER, COLROW (corrected), DEGPHI
        (psi(9) = 120, n_y <= 9), PHASE (t = P_R g), LOC; then the sentence from Theorem 3.76(c)
   3.87 Proposition (aligned pairs: cross pairs, zero blocks, mixed profile) <- AL2-DICH, AL2-ZB (referee's general bound),
        AL2-LOWRANK, AL2-DIMV (stated for 4-sets N with P_1 1_N = 0, so that it does not depend on the theorem after it)
   3.88 Theorem (mixed profile)                                             <- AL2-MIX, -MIX-Z10, -MIX-Y, -MIX-F4, -MASS-F4,
        -1111-CLASS (T_z = |tau_z|^2), -1111-MIX, -1012-MIX
   Section 9 bullet: SEV-GD with the general row identity (row identity proved inside 3.84(e)).
   Renamed symbols (clashes with the file): y_b -> omega_b, psi(n) -> rho_n, m_a -> n_a.
- 19:21 First version of 3.84-3.88 and the Section 9 bullet inserted in exclusions/13; README row 13, RESULTS rows (2), (4),
  3.9/3.10 header, bullets, Routes, Open, Files updated. Next: numerical re-check of the formulas as written, then
  proofreading of the inserted text.

## Second resumed session
- Resumed 04:28 UTC (Fri Dec 25 2026) after a further external pause (last edits before it: 19:24 UTC, Dec 24).
  Working time used before the pause: about 15 + 49 = 64 minutes, so about 26 minutes of the 90 remain: deadline 04:54 UTC.
  State found: Task 0 done; first version of 3.84-3.88, Section 9 bullet, README row 13 and RESULTS.md edits in place.
  To do: re-read the sources, check the inserted text against them (proofs, constants, cross-references), numerical re-check.

- Source comparison done (reading and re-derivation by hand, no script): 3.84-3.88 and the Section 9 bullet against
  round5_results.json (field `corrected_statement` holds the fixes) and the three round-5 VERDICTS.md. No discrepancy
  found; all fixes applied; EP-8 only as an open question.
- README row 13 read: statements list and topic line agree with exclusions/13. RESULTS.md read: rows (2) and (4) carry
  one round-5 sentence each; 3.10 header, bullets 3.84-3.88, Routes, Open, Files read. Next: numerical re-check of the
  formulas as written in exclusions/13 (script recheck.py in this folder).
- Numerical re-check done (04:38 UTC): `recheck.py`, output in `recheck.log`. The formulas are typed in from the text of
  exclusions/13; configurations from the referees' generators (42 seven-plane, 24 eight-plane tails, 24 aligned, 24 mixed
  operator models) and the 21 test realizations. Everything agrees (largest error 3.6e-14; rho_4..rho_9, U(1..8), the Gram
  constants and the P_1 entries exact or to rounding). Event-level statements are only tested where a test realization
  exists ((RI), Section 9, the hypothesis of 3.84(a)). Next: check that the cited parts of 3.68, 3.74-3.81 exist.
- Task 0, numerical part (04:41 UTC): `recheck7.py`, output in `recheck7.log`: the printed formulas of 3.73(a), (b), (d),
  3.74(b), (d), 3.75(a), (g), 3.78(a)-(d), (f) and 3.79(b), (c), (e) hold on 36 synthetic seven-plane configurations,
  24 aligned ones and the 21 test realizations (largest error 7.3e-14). No further transcription error.
- Citations in 3.84-3.88 compared with the statements they cite (3.1, 3.2, 3.62, 3.68, 3.74-3.76, 3.78-3.81): correct.
  Header 'Statements' line = order in the file = README row 13 (37 statements); every script named in 3.84-3.88 exists.
- Left as is: the RESULTS.md bullet of 3.82 says "(10,10,x)" without "x <= 12" (not among the edits of this task).
- Final state: exclusions/13, exclusions/README.md and RESULTS.md as edited in session 2 (19:23 UTC); this session added
  only recheck.py, recheck7.py, their logs and this log. Nothing left out except the conjecture EP-8, which is mentioned
  as an open question. Entry written 04:41 UTC (deadline 04:54).
- Reran count_mix.py, count_mix2.py, check_m7.py (04:41 UTC): outputs identical to their logs. They show that the counts
  alone exclude only m = 1 (count_mix.py) and m = 1, 2 (count_mix2.py) in the case (11, 11); m = 7, 8 are excluded by the
  hand argument (Proposition 3.87(d), Theorem 3.80(d), 3.88(c)), as the referee's table says. The last sentence of the
  proof of 3.88(h) did not say this. CHANGED: two sentences added there (exclusions/13, end of (h)). So exclusions/13 was
  edited once in this session, after all.
- Reran the scripts cited in the "Checks" paragraphs of 3.84 and 3.86 (all of round5/seven, round5/eightplanes and
  verify-eightplanes; in verify-seven ref_check, ref_r19, ref_half8; output not saved) and re-read the logs of ref_comb,
  check_mix, check_pair, vcheck and vgenuine: every number quoted in the text agrees.
- End of this session: 04:43 UTC (deadline 04:54). Net changes of the session: exclusions/13 end of the proof of 3.88(h);
  recheck.py, recheck7.py and their logs; this log.
