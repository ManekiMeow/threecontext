# Round 9 writer log

Start: Fri Dec 25 19:34:23 UTC 2026. Deadline (180 min): 22:34:23 UTC.

Task: write round-8 verified results into exclusions/13-pair-reduction.md, Section 7,
from 3.120 on; update Section 7 intro / Open questions, header, file list,
exclusions/README.md row 13, RESULTS.md rows (2), (4), section 3.10, Open bullet, Files.

## Progress


- 19:40 UTC: read CONTEXT2-9, all of exclusions/13 (3420 lines), round8_results.json entries
  for all four directions (claims and verdicts). Next: VERDICTS.md files, then write.

- 19:52 UTC: read all four VERDICTS.md. Plan of numbering (may shift):
  (1) 3.120 D19C-ID + UNC-A; 3.121 UNC-B (c.-a.); 3.122 NRCOVER + UNC-COUNT; 3.123 matrix lemma
      (R2G-AB general part, RG-OMEGA (i), (ii)).
  (2) 3.124 tail of 3.112 continued (RG-SYM, RG-LIN, RG-RELAX, R2G-AB applied, R2G-TOP-INEQ);
      3.125 lemma R2G-TAILBC (c.-a.); 3.126 theorem SMALL2 + TOP + WINDOW (c.-a.); R2G-NUM remark.
  (3) 3.127 R1-DEG4/DEG1; 3.128 R1-DD + R1-AROW; 3.129 R1-TAIL (a)-(f), (d)-(f) c.-a.;
      3.130 R1-TRINE (corrected, only new part vs 3.97/3.110); 3.131 R1-CONS (corrected); R1-TAIL-NUM remark.
  (4) 3.132 H8-PHI0, H8-DEG2 (new part vs 3.118(c)(ii)), COLB (new part vs 3.101(e), 3.118(d)),
      COL-CS remark (referee: not new, = 3.86(e) + 3.101(a)); 3.133 YZ-CALC + TAIL-COVER;
      3.134 k = 2 structure; 3.135 k = 2 with small varpi; 3.136 theorem K2-CLOSE+; K2-RED remark.
  (5) 3.137 D19C-DEG1COVER; PM and SDP-SAT remarks.
- Renamings (planned): theta*_X -> varpi_X (ϖ_X); D = Pi_Y - Pi_Z -> 𝒟; S = Pi_Y + Pi_Z - 1 -> 𝒯;
  A(u) -> 𝒜(u); h = Eg_x (d19c) -> Eg_x written out (h is El in the file); R_e(U) -> ℛ_e(U);
  kappa (UNC-COUNT) -> k (proof only); tau1 -> θ_1; D_AB, D_AC, D_BC -> tr|Θ_AB|, ...;
  D*_AB -> tr|H_{B_1}|; theta_AB (r1seven) -> ϑ_AB; rho = c_a/c_b -> q; rho_a = |r_a|^2 written |r_a|^2.
- 20:0x UTC: finished reading the needed parts of exclusions/13 (3.86, 3.89-3.92, 3.97-3.99, 3.101-3.102,
  3.108-3.119). Notes: RG-SYM is already the formula for H_C in 3.112(d) and its B-analogue in the proof
  of 3.112(d): not restated (mentioned in a remark). COL-CS = 3.86(e) + 3.101(a) (referee): remark only.
  YZM = 3.119(d) in coordinates: not restated. R1-TRINE full covering = 3.110(b) for (B, C): cited.
  The GF identity of R1-DEG4(1) is Lemma 3.59 (and 3.86(e) proof) for rank one: cited, not re-proved.
  M_12 of R1-DEG4 = 3 conj(sigma_w) with sigma_w = sum s_a lambda_a as in the proof of 3.86(e).
- 19:5x UTC: group (1) written and inserted: 3.120 (D19C-ID + UNC-A), 3.121 (UNC-B, c.-a.),
  3.122 (NRCOVER + UNC-COUNT; the degree-one count of UNC-COUNT is in (c), with |Y| = 10 made explicit),
  3.123 (R2G-AB general part, RG-OMEGA (i), (ii); the application of RG-OMEGA to 3.112(h) as a remark).
  Backup of the original file: scratchpad only. Wrapping done by a script (no line starts with a Markdown marker).

## Session 2 (continuation by a new writer agent)

Start: Sat Dec 26 06:37:27 UTC 2026. Deadline (180 min): 09:37:27 UTC.
Found 3.120-3.123 (group (1)) already in exclusions/13 (lines ~3249-3380). Continuing with group (2).
- 06:50 UTC: group (2) written and inserted: 3.124 (RG-LIN (a), (b), RG-RELAX (c), R2G-AB applied (d), R2G-TOP-INEQ (e);
  RG-SYM in the remark, as it is the B-analogue of the H_C formula of 3.112(d)), Lemma 3.125 (R2G-TAILBC, c.-a.),
  Theorem 3.126 (R2G-TOP corrected as (a) [any partition] + last clause of (b) [positive (10,10,x)], R2G-SMALL2 (b),
  R2G-WINDOW (c)); R2G-NUM as the numerical remark after 3.126 (with the referee's caveat that for n_t = 5 the
  eps-restricted value is not monotone). Renamings: Y_B (block of RG-LIN) written out as (√3/2)P_{B_1}JΓ†; N = JJ†
  written out; Lam -> Λ′; g_1, g_2 (eigenvalues of Γ†Γ) -> ε_1, ε_2; x, y (= min, max |κ_j − 1/2|) -> q_−, q_+;
  D_AB, D_AC, D_BC -> tr|Θ_AB|, tr|Θ_AC|, tr|Θ_BC|; D*_AB -> tr|H_{B_1}|; tau1 -> τ; A*, B* -> A_R, B_R;
  xmin(c) -> t(c); interval endpoints lo, hi -> y_1, y_2. wrap.py extended (4-space continuation lines).
