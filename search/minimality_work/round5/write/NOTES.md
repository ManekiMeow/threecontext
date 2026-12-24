# Round 5 writer log

Start: Thu Dec 24 13:35:15 UTC 2026
Deadline: 14:55:15 UTC (80 minutes after start)

Task: write round-4 verified results as section 7 "Sub-cases of the nine-block regime"
of exclusions/13-pair-reduction.md (statements from 3.73), renumber old sections 7, 8 -> 8, 9,
update header, README row 13, RESULTS.md rows (2), (4), section 3.10, Files.

## Log
* 13:37 Read CONTEXT2-5, exclusions/13 (full), README, RESULTS rows (2), (4), 3.9 bullet, 3.10, Files;
  round4_results.json (attack/verify rank1, aligned, dim19; verify twoten), verify-twoten/claims.json,
  round3/twoten/NOTES.md, the four VERDICTS.md, aligned/NOTES.md, round3 frame entry 4.
  Plan (11 statements, reading order):
   3.73 Lemma (sectors; block form of Lemma 1.1)       <- SECTOR S1-S3, BLOCK-L1 (fixed proof: cite Cor 3.62)
   3.74 Lemma (common trine planes; triple identity)   <- R3-TRINE/TRINE, R3-F6, RK1-TRIPLE
   3.75 Proposition (rank-one calculus)                <- RK1-ID, RK1-CHAR (fixed: multiplicity >= 8, 9 iff nu = 1/4)
   3.76 Theorem (eight common trine planes)            <- NT (proof of R3-NT via Lemma 3.68), RK1-8, GP8
   3.77 Theorem (sector correlation)                   <- SC (+ (10,10,12) variants)
   3.78 Proposition (seven planes; splits)             <- RK1-7 (fixed S3 signs for Z), RK1-SPLIT
   3.79 Proposition (aligned calculus)                 <- R3-AL-CALC, AL-FORMS (fixed F2), AL-SPLIT (+caveat)
   3.80 Theorem (positivity, aligned)                  <- GEN-3PATH, AL-POS, AL-SPERNER-YZ, AL-DEG2
   3.81 Theorem (near-isoclinic aligned)               <- R3-AL3, R3-U3, AL-NI, AL-ISO-INT, frame entry 4
   3.82 Proposition (cross-degree one)                 <- R3-DEG1 (fixed strictness), DEG1-COUNT, DEG1-E, D19-DEG1, HALL-H
   3.83 Proposition (connectivity, Hall)               <- CONN (corrected: positive), HALL
  Bullets in section 9 (smaller facts): GLOBAL-ID, PARSEVAL, MERGEQ, NOGO. Open questions only: RK1-CONJ, CONJ-DEG1-19.
* 16:06 Session resumed after a pause (the harness paused the session; files unchanged since 11:43).
  The 14:55 deadline has passed; continuing at full speed and reporting the overrun in issues.
* 16:26 exclusions/13: new section 7 (Lemma 3.73 - Proposition 3.83) inserted before 'Which pairs extend';
  old sections 7, 8 renumbered 8, 9 (no other internal references to them existed); four bullets added to section 9
  (global identity, Parseval frames, merging, Fillmore no-go); header Statements line and computation-file list updated;
  pointer to section 7 at the end of section 5. Order changed from the 13:37 plan: 3.82 = connectivity/Hall (incl.
  Lemma H), 3.83 = cross degree one (uses 3.82(c)). AL-DEG2 written with one uniform proof (the referee's argument
  for cases (iii)-(vi) applies verbatim to (i)-(ii)). RK1-7 (S8)-(S10) column/u-identities and DEG1 (c)'s link to
  Thm 3.17 left out (consolidation); gamma <= 1 kept with its short proof.
* 16:30 README row 13 (topics, statements 3.73-3.83); RESULTS.md rows (2) and (4) (one sentence each), section 3.9 pair-level
  bullet, section 3.10 header and eleven bullets (3.73-3.83) before Proposition 3.57, routes bullet extended (section 9
  bullets), an 'Open' bullet, Files entry (rounds 1-5, round3/twoten and round4 check folders).
  Self-check: 11 statements, 11 proofs; no stray draft text; no clash of the numbers 3.73-3.83 elsewhere in RESULTS.md
  or exclusions/; no other file referred to the old section numbers 7, 8 of exclusions/13.
  Gaps: none found; every referee fix applied (CONN positivity, RK1-CHAR multiplicity >= 8, RK1-7 Z-signs, AL-FORMS (F2)
  equivalence, R3-DEG1 unconditional strictness, BLOCK-L1 sector exclusion via Cor 3.62, HALL-H positivity via Thm 1.2,
  HALL slip S = X). Conjectures only as open questions (RK1-CONJ, CONJ-DEG1-19).
  Deadline note: the session was paused by the harness between about 13:38 and 16:05; work finished 16:31 UTC.
