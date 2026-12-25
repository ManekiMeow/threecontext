# Round 8 writer log

Start: Fri Dec 25 12:03:38 UTC 2026. Deadline (150 min): 14:33:38 UTC.

No git commands are run (main session reviews and commits).

## Plan
- Read CONTEXT2-8, exclusions/13-pair-reduction.md, exclusions/README.md, RESULTS.md.
- TASK 0: proofread 3.89-3.104 against round6 sources.
- TASK 1: write round-7 results as 3.105 onward, groups (1)-(5) in priority order.
- Update intro list of Section 7, Open questions, header Statements line, computation-file list, README row 13, RESULTS.md rows (2),(4), section 3.10, Open bullet, Files.

## Log

### TASK 0 (12:04-12:07 UTC; date -u at the end: 12:07:01)
- Read CONTEXT2-8, exclusions/13 Section 7 (intro, 3.89-3.104, Open questions), round-7 writer log.
- Dumped round6_results.json claims/verdicts (scratchpad only) and compared 3.89-3.104 statement by statement:
  3.89 RK2-HALF/RK2-DUAL; 3.90 RK2-DEG+/RK2-D5 (re-checked the (alpha), (beta) certificates: 8x^2+6y^2 = 32x^2/3 = 1,
  sum V = 32x, max row 4x, bound sqrt(3/8); (beta) B_V^T B_V = [[0.8328, 0.32],[0.16, 0.68]] recomputed, sum V = 9.52,
  max row 1.2, 89/150); 3.91 S2-BUDGET/S2-DEG34 (signs of Delta_XY, (e), (f), (g)); 3.92 R6-ORDFORM/R6-ORD/R6-GOOD8
  (mu = 8/45, 4/15, 1/4 -> 2/5, 3/5, 3/4); 3.93 R6-FAR (table r = 1..9 recomputed from 8(r-1)(s-1)+9(r+s-2) < 81),
  R6-PINT; 3.94 R6-MIN (steps 1-5 against the source formulae); 3.95 RK2-ID/RED; 3.96 RK2-POLAR/RK2-56 (q^2 minimum
  0.111373, mixed bound 0.57017, sigma < 0.1387, ||Upsilon||^2 < 0.0347, sum < 0.18493); 3.97 S2-SHAPE/ZDISC/SPARSE/DEG-C
  (nu_*(x) values and the referee's 0.8111, 0.7352 recomputed); 3.98/3.99 (thresholds 0.54, 0.58/0.70/0.745, 1.86, 0.28,
  0.0577, 0.52, 0.226); 3.100 (R6-Z9, R6-SIG, tr E^3 <= 3 sigma); 3.101-3.104 (C8-*; 1/33, 1/12, K-ranges -7 <= K <= 9
  <=> nu <= 1/7 or nu >= 1/3, K <= 9/7 <=> nu >= 5/6, the star inequality from (*) with p = 1).
- Cross-references checked: Lemma 3.74(b), Prop 3.82(a), Cor 3.62, Prop 3.83(b) (u >= 16/25), Theorem 3.1 of [01] and
  Corollary 3.2 of [03] exist where cited; Checks numbers of 3.102 agree with the referee's final summary table (68 edges,
  261 realizations).
- Result: no transcription error found in 3.89-3.104; no change made in TASK 0.

### TASK 1 (start 12:08 UTC; sources read by 12:16)
- Read the round-7 claim dumps and verdicts (seven3, rank56, eight3, d19b; scratchpad copies of round7_results.json
  entries) and the exclusions/13 statements they build on (3.74, 3.75, 3.83, 3.86, 3.89-3.104, the paragraph before
  Lemma 3.98 and the eight-plane setting before 3.101), README row 13, RESULTS.md table rows (2), (4), section 3.10, Files.
- Constants recomputed in python before writing: DEG1-NB roots 0.235398, 0.058223, 0.045047, 0.113780; f(0.0977) =
  +6.0e-4, f(0.0978) = -1.0e-3; R56-SMALL roots eps* = 0.0028457952 (m = 1), 0.0014863936 (m = 2), 1/360 -> 0.047727,
  1/680 -> 0.048070 (both <= 29/600 = 0.048333); SEV3-REMAIN 0.540187 and threshold 0.470284; E8-NU 0.9949747;
  3.96(g) upper end (4/3)(1/4 - 19/12 + 2 sqrt(13/24)) = 0.184836; COV 15/16 and 3/2; 4/163/8 = 1/326.
- Planned renamings (round-7 symbol -> exclusions/13 symbol):
  * seven3: contexts (W, X) -> (X, Y) (W = psi^perp in Section 7); Y^W_X -> Theta_XY; D_WX -> theta_XY (tail number,
    written ϑ_XY); c(S) -> m(S); D(a) -> N_D(a); Cov(a) -> Cov_Y(a); kappa_X(W) -> γ_Y(X) (kappa is used for principal
    cosines); O (Gram block) -> Y_XY (overlap matrix of Prop 3.82); V of SEV3-ZB -> M (V is the test matrix of SEV3-CD);
    M of the CD-RATIO proof -> K; W_R -> X_R; h_1, h_2 -> h_8, h_9 (as in Prop 3.96(a)).
  * rank56: Y_B^A -> Theta_AB, Y_C^A -> Theta_AC, Y_C^B -> Theta_BC; D_AB etc. -> tr|Theta_AB| etc.; kappa_HS ->
    ||Upsilon||_HS; X = (sqrt3/4)Gamma written out (X clashes with context names); A*, B* -> A_R, B_R (Lemma 3.98 style)
    and D's of TAIL3LE -> ϑ_AB, ϑ_AQ, ϑ_BQ; N (sum of non-trine planes) -> N_1; R1, B1, C1 -> R_1, B_1, C_1;
    W = sign(Theta_AC) -> W_C, W_B -> W_{B_1}; matrix X of R56-BLOCK -> K.
  * d19b: Lambda_r(YZ) -> β_r(Y, Z) (Lambda is used for Λ_X, Λ_N and the operator Λ of Lemma 3.98); delta =
    2c_a/(1-c_a) written out (δ_x = 1/9 - c_x in Prop 3.72); rho = c_a/c_b -> q; K (DEG1-COL) -> K_ab.
  * eight3: N = G - 2K -> 𝒮 = G - 2G′ with G = Y_AX, G′ = (<g_a|Pi_{X^c}|g_x>); eps (sign pattern) written out;
    xt_x -> x̃_x; K^{YZ} written out as (<g_y|Pi_A|g_z>); G_YZ -> Y_YZ; eta (E8-IRR) -> t (η = 1/4 - ν in Thm 3.103);
    X' -> X^c.
- 12:25 (date -u) group (1) written: Prop 3.105 (SEV3-CD (a), SEV3-CDRATIO (b), SEV3-ZB identity (c)), Lemma 3.106 (R56-BLOCK,
  with the two special cases P_s = 1 and P_b = 1), Lemma 3.107 (R56-NT). Inserted after the Checks of 3.104 with a
  short transition paragraph (folders, notation Y_XY, s_X, N_D(a), Cov_Y(a)). Left out: the informal remarks of SEV3-CD
  ("D = K_10 gives (3/4)*9", "for sparse D no better than DUAL"), which the referee called informal and not load-bearing.
  Referee script for BLOCK identified by grep: verify-rank56/ref_str.py.
- group (2) written: Prop 3.108 (SEV3-COV (a)-(d), the new part of SEV3-REMAIN as (e), the seven-plane form of SEV3-ZB
  as (f)), Prop 3.109 (SEV3-KORTH), Prop 3.110 (SEV3-PRIV (a)-(e), the exact-trine case of SEV3-ZB as (f)), and one
  numerical remark (SEV3-H0, SEV3-PRANGE, SEV3-MT). Renamings in addition to the plan: KORTH's K_C -> Q_S (C is a
  context name); MT's m(t) -> M(t) (m(.) is the mass). Wording choices: PRANGE's covering sentence is given as "a
  plausibility count without a certificate" (the referee's reading); the remark on (a) for gamma >= 8/9 follows the
  referee. The source's "(10,10,x), positive" setting is kept; "No event is rigid" is cited from Corollary 3.2 of [03].
- group (3) written: Lemma 3.111 (R56-TAIL3LE), Prop 3.112 (R56-STR (a)-(e), R56-RED as (f), R56-LOSS as (g), R56-DUAL as
  (h)), Theorem 3.113 (R56-SMALL), one numerical remark (R56-NUM, R3-NUM). Renamings: A*, B* -> A_R, B_R; D_AB, D_AC, D_BC
  of TAIL3LE -> theta(A_R,B_R), theta(A_R,Q), theta(B_R,Q) (theta(V,Q) defined for a contraction Q); Y_B^A, Y_C^A, Y_C^B ->
  Theta_AB, Theta_AC, Theta_BC; X = (sqrt3/4)Gamma written out (X is a context name); H*_B -> H_{B_1} (the star could be
  read as an adjoint); N (sum of the non-trine N_k) -> N_+ (replaces the N_1 planned earlier); R1, B1, C1 -> R_1, B_1,
  C_1; W -> W_C, W_B -> W_{B_1} in DUAL; kappa_HS -> ||Upsilon||_HS. In (h) the constant mu(1/4 + 3eps/4) is written
  mu(1 + 3eps)/4. rank Gamma = m kept with its proof (only rank <= m is used). The upper end 0.18484 of Theorem 3.113 is
  derived from the proof of 3.96(g) in the text (the printed 0.186 is a rounding), as the referee did.
- group (4) written: Prop 3.114 (KF19 (i)-(iv) as (a)-(c)), Prop 3.115 (DEG1-LINE (a)-(c) for a 10-event context of any
  realization, as the referee noted that the proofs need no d = 19, and (e) as (d)), Prop 3.116 (DEG1-KF (a)-(d) as
  (a)-(c), DEG1-LINE(d) as (d), DEG1-COL as (e), DEG1-NB as (f)). PRIOR-COLID is cited as the column identity in the
  proof of Proposition 3.91(b) (not restated). Renamings: Lambda_r(YZ) -> beta_r(Y,Z); KF19's operator N = Y'+Z'-1/2 ->
  S + 1/2 with S = Y'+Z'-1 of Proposition 3.100(d); delta written out as 2c_a/(1-c_a); rho -> q; K -> K_ab, with the
  equivalent form (3c_b - c_a)/(1 - c_a) added (one line of algebra; it makes 0 < K_ab <= 3c_b evident); m = m(M)
  written m(M); L, R of the NB proof -> lambda, varrho. Block vectors for k_j in {0, 1} described explicitly.
- group (5) written: Prop 3.117 (E8-SIGN; (R), (C) and the frames as (c), with the remark that their scalar forms are
  the row and column identities of Proposition 3.86(d) and that E8-MIN reduces (3P), (SA), (O) and SS^* to (R), (T2)
  and the frames), Prop 3.118 (E8-ISO (a), with a pointer to 3.82(a); E8-SPERNER (b); E8-DEG (c), whose identity is the
  row identity of 3.86(d), so only the consequences (i)-(iii) are new; the new part of E8-IRR (d); E8-NU (e)),
  Prop 3.119 (E8-FK (a), (b), E8-MATCH (c), E8-YZRANK (d)), and one numerical remark (E8-NM, E8-FROZEN, E8-RMAP).
  PRIOR-R and PRIOR-C8F are not restated (Proposition 3.86(d), Proposition 3.101(a)). Renamings: N = G - 2K -> S (script
  S) = Y_AX - 2G' with G' = (<g_a|Pi_{X^c}|g_x>); X' (other 11-event context) -> X^c; xt_x -> x~_x; K^{YZ} written out;
  G_YZ -> Y_YZ, G_AX -> Y_AX; IRR's eta -> t (eta = 1/4 - nu_X in 3.104); ISO's e^{it} -> e^{i theta}; |b_x| kept
  (B_x of 3.86 is real but may be negative, so |b_x| = |B_x|); m_N -> m(N); 0^{|X|-10} -> 0 (|X| = 11 here).

## Restart (continuation run)
- Restart: Fri Dec 25 18:08:51 UTC 2026 (date -u). New deadline (150 min): 20:38:51 UTC.
- State found: the log above ends with "group (5) written" (12:46). File times show later unlogged edits:
  exclusions/README.md 12:48, RESULTS.md 12:54, exclusions/13-pair-reduction.md 12:54. Statements 3.105-3.119 are in
  exclusions/13 (Section 7, before "Open questions"); README row 13 lists them; RESULTS.md rows (2), (4) and §3.10
  bullets mention them. Plan for this run: (i) check which of the "Also update" items are done, finish the rest;
  (ii) proofread 3.105-3.119 against the round-7 sources (claims and verdicts) and fix transcription errors;
  (iii) log everything.
- 18:17 Status check (no edits yet): all "Also update" items are present in the files: Section 7 intro list (3.105-3.119
  bullets), Open questions paragraph (mentions 3.108(e), 3.112, 3.113, 3.116(f), 3.117-3.119), header Statements line,
  computation-file list (round7 folders and referee folders), README row 13, RESULTS.md rows (2) (Theorem 3.113) and
  (4) (Proposition 3.116), §3.10 bullets 3.105-3.119, the Open bullet, the Files section (rounds 1-8, round7 folders).
  Remaining work: proofread 3.105-3.119 and the updated paragraphs against the round-7 sources.
- 18:21 (date -u) Proofreading of 3.105-3.119 against round7_results.json (claims + verify entries), verify-*/VERDICTS.md:
  every statement, proof step and constant re-checked (seven3: CD, CDRATIO, ZB, COV, REMAIN(4), KORTH, PRIV, H0, PRANGE,
  MT; rank56: BLOCK, NT, TAIL3LE, STR, RED, LOSS, DUAL, SMALL, NUM, R3-NUM; d19b: KF19, DEG1-LINE, DEG1-KF, DEG1-COL,
  DEG1-NB; eight3: SIGN, MIN, SPERNER, ISO, DEG, IRR (new part), NU, FK, MATCH, YZRANK, NM, FROZEN, RMAP).
  Recomputed in python: 0.540187 / 0.470284 (3.108(e)); 0.572822 (H0); 0.0028457952, 0.0014863936, 1/360 -> 0.0477268,
  1/680 -> 0.0480697, 0.138627, 0.184836 (3.113); the four closed forms of 3.116(f) and f(0.0978) = -0.000995;
  (1 + sqrt 0.98)/2 = 0.9949747. Cross-references checked: Lemma 3.98(a)-(c), Theorem 3.99(c), Prop 3.96(e)-(g),
  Prop 3.83(a),(b),(e),(f), Prop 3.100(a),(d), Prop 3.75(a),(b),(g), Prop 3.86(a),(c),(d),(e), Prop 3.101(a),(e),(g),
  Theorem 3.76(b)(3) (tau_Y = <y2|z1>, tau_Z = <z2|y1>), Corollary 3.2 of [03] (no rigid event in the 11-event contexts
  of (10,11,11)). No error in the mathematics of the statements and proofs. Fixes to make (transcription/notation):
  (F1) remark after 3.117: Xi_S = sum x~x~^* clashes with Xi of Prop 3.100(b) -> rename to script G_S; reflow the
       169-character line there.
  (F2) remark after 3.113: "With the threshold 0.54 of Lemma 3.98(a) instead of Lemma 3.111 ..." is imprecise (Lemma
       3.98(a) needs a projector with equality in the constraint, the triple of 3.112(f) has -1/8 - 3eps/8): the
       referee's fallback is Lemma 3.111 at 0.54, proved by the round-6 run of ref_bb_iv.cpp at 0.54 (soundness argument
       of the proof of Lemma 3.111). Rephrase.
  (F3) numerical remark after 3.113: the referee reproduced 0.5224 (eps = 0.01) and 0.5109 (eps = 0.05) for n_t = 6 and
       0.5091 at eps = 0.15 for n_t = 5 (not 0.4946); say so.
  (F4) Open questions: "0.0015 < eps < 0.185 for n_t = 5" rounds the proved lower end 0.0014863 inward; use the exact
       window of Theorem 3.113 (0.0028457 < eps < 0.18484, 0.0014863 < eps < 0.18484).
  (F5) RESULTS §3.10 bullet 3.116: "c_a/c_b > 0.2354" rounds (86 - 8 sqrt 70)/81 = 0.2353975 inward -> 0.2353.
  (F6) RESULTS bullets: 3.108 ("where gamma < 8/9 is" reads as a claim -> "if ... is below 8/9"); 3.112 (the Idea cites
       Lemma 3.106, which the proof does not use -> triangle inequality and pinching, Lemma 3.106 for the refinement);
       3.113 (add the scope (10,10,x), r = 2); 3.117 (clarify, reflow the 162-character line).
  (F7) computation-file list: check_dd.py belongs to SEV3-DD, which is not in the file (trivial) -> drop it.
  (F8) Section 7 intro bullet for 3.108-3.110: the covering bound does not "force a pair with theta < 0.54" (Lemma
       3.98(a) does) -> rephrase.
- 18:24 (date -u) Edits in exclusions/13-pair-reduction.md:
  (F1) remark after Proposition 3.117: Xi_S -> 𝒢_S ("for S ⊆ X" added); renaming logged here (Xi is the matrix
       Y_XY - Y_XZY_ZY of Proposition 3.100(b)); the 169-character line split; Checks paragraph of 3.117 reflowed, and the
       referee's ref_synth8.py precision "to 2·10⁻¹⁵" attached to the items the referee reports with that precision
       (factorizations, SS^*, S^*S, spectra, Gram forms), "(R), (C) and the frames" listed without a number (the
       referee's VERDICTS.md lists them without one).
  (F2) remark after Theorem 3.113: replaced "With the threshold 0.54 of Lemma 3.98(a) instead of Lemma 3.111, the same
       proof works with 13/300 in place of 29/600" by: Lemma 3.111 at 0.54 is certified by the round-6 run of
       ref_bb_iv.cpp at theta = 0.54 (the proof of Lemma 3.111 applies to it unchanged); with it the proof works with
       13/300, i.e. eps <= 0.002307 (n_t = 6), 0.001200 (n_t = 5) (recomputed: 0.0023077, 0.0012004; 7/12 - 13/300 =
       0.54). Source: verify-rank56/VERDICTS.md lines 92-93.
  (F3) numerical remark after Theorem 3.113: "(the referee's ref_hunt_tilt.py reproduces these values)" -> it reproduces
       0.5224, 0.5109 and, for n_t = 5, 0.5091 at eps = 0.15 (VERDICTS.md line 116; the agent's 0.4946 for n_t = 6 at
       eps = 0.15 is in opt_eps_m1.log and opt_eps_k34_m1.log, not re-run by the referee); added "e.g. 0.5091 at
       eps = 0.15" for n_t = 5 (opt_eps_m2.log, opt_eps_k34_m2.log).
  (F4) Open questions: window "0.0028 < eps < 0.185 / 0.0015 < eps < 0.185" -> "0.0028457 < eps < 0.18484 /
       0.0014863 < eps < 0.18484" (the old lower end 0.0015 was above the proved 0.0014863); lines reflowed.
  (F7) computation-file list: check_dd.py dropped (SEV3-DD is not written up: it is correct but trivial, the sum of the
       two D-edge relations <g_a|Theta_XY|g_b> = -(3/4)s_as_b used in the proof of 3.105(a); the previous run left it
       out without a log entry, recorded here).
  (F8) Section 7 intro bullet for 3.108-3.110 rephrased: the pair with theta_XY < 0.54 comes from Lemma 3.98(a), the
       covering bound gives the event with five covering partners in it.
  (F1, continued) The ref_synth8.py precisions now follow verify-eight3/VERDICTS.md lines 41-46 (factorizations
       8.9e-16, SS^* and S^*S 2.1e-15, spectra 4.3e-15, Gram forms 2e-15; (R), (C), frames without a number); the json
       verify entry had "<= 2e-15" for all of them. ref_genuine8.py "to 1.1·10⁻¹⁴" kept (json verify entry).
- 18:29 (date -u) Further edits:
  * exclusions/13, numerical remark after Theorem 3.113: the n_t = 6 values 0.5224, 0.5109 are those for |C| = 11, 12
    (opt_eps_k34_m1.log; for |C| = 10, opt_eps_m1.log has 0.5209 at eps = 0.01); added "(the larger values, those for
    |C| = 11, 12; logs ...)"; joined a broken line; reflowed the Checks lines of the remark after 3.113.
  * RESULTS.md §3.10 bullets: 3.108 ("where gamma < 8/9 is" -> "if the largest mass gamma ... is below 8/9", as in
    3.108(a)); 3.109 and 3.112 reflowed (lines over 120 characters); 3.112 Idea ("and Lemma 3.106" -> the loss is the
    triangle inequality with pinching, as in the proof of 3.112(g); Lemma 3.106 only enters the remark after it);
    3.113 (scope added: "(10,10,x) with r = 2 and n_t = 7 - m in {5, 6} on a 10-event context", as in the theorem);
    3.116 ("c_a/c_b > 0.2354" -> "0.2353": the exact bound is (86 - 8 sqrt 70)/81 = 0.2353975); 3.117 (reflowed the
    162-character line); Open bullet ("conjectured for 0.0014 < eps < 0.185" -> "conjectured for the rest of the window
    eps < 0.18484"; reflowed the long line it produced).
  * Checked and unchanged: RESULTS rows (2), (4) (one sentence each on Theorem 3.113 and Proposition 3.116), §3.10 intro,
    Files section; exclusions/README.md row 13 (topics and the statement list agree with the header of exclusions/13);
    the computation-file list (every listed file exists in round7/*; check_dd.py removed, see F7); Proposition 3.118
    remarks and Checks against E8-SPERNER/E8-DEG/E8-IRR/E8-NU checks; numerical remark after 3.119 against E8-NM,
    E8-FROZEN, E8-RMAP and verify-eight3/VERDICTS.md lines 109-113.
- 18:30 (date -u) Final checks: bracket balance of every paragraph of the new Section 7 text and of the RESULTS bullets
  3.105-3.119 and the Open bullet (all balanced); no remaining use of Xi_S; Lemma 3.106 and Lemma 3.107 re-derived once
  more (Gram forms Z_+, Z_-, the decomposition of T, the n_t ranges). Claims coverage: every round-7 claim with verdict
  correct is written up or deliberately covered elsewhere: PRIOR-R = Prop 3.86(d), PRIOR-C8F = Prop 3.101(a),
  PRIOR-COLID = proof of Prop 3.91(b), the old part of SEV3-REMAIN = Theorem 3.99(c), the old part of E8-IRR =
  Prop 3.101(e), SEV3-DD left out as trivial (see F7); the conjectures SEV3-CLOSE, C8-PAIR-OPEN and R56-MONO are
  only in the Open questions (and in the RESULTS Open bullet). No gap found; no statement removed.
- Files changed by this task (both runs): exclusions/13-pair-reduction.md, exclusions/README.md (row 13, first run),
  RESULTS.md, search/minimality_work/round8/write/NOTES.md. No git command was run.
- End of continuation run: 18:30 UTC.
