# round8 / r2gap  NOTES

START: 2026-12-25 12:03:41 UTC
DEADLINE (90 min working time): 2026-12-25 13:33:41 UTC

Direction r2gap: close the rank-two window (r=2, n_t in {5,6}, degrees <= 3), then rank three.

## Log
- 12:03 started; reading CONTEXT2..8, exclusions/13, round7/rank56.

### entry 1 (12:30 UTC) reading done; reformulations (PROVED, elementary; to be checked numerically)
Read CONTEXT2-8, exclusions/13 (3.89-3.99), round7/rank56/NOTES.md, verify-rank56/VERDICTS.md, ref_bb_iv.cpp.
Setting of R56-STR (m = 1, 2): R = N (+) R1, A_R = U_1 (+) L, B_R = span(b_k) (+) B1, C_R = span(c_k) (+) C1, Gamma, J, eps.
F1 (B/C symmetry). P_L Pi_B P_L = P_L Qh_B P_L and P_L Pi_C P_L = P_L Qh_C P_L with Qh_Y = (3/4) sum_k phat_k phat_k^* + P_Y1
   (positive contractions on span(phat) (+) R1); so the LL blocks of Theta^A_B and Theta^A_C have the SAME form
   (3/4)Gamma^*Gamma + J^* P_Y1 J - 1/4 and the off-diagonal blocks are +-X (sign irrelevant): B and C enter symmetrically.
F2 (B-side form, linear in P_L). On B_R = span(b_k) (+) B1: Theta^B_A = P_{B_R} P_L P_{B_R} - P_B1/4
   = [[(3/4) Gamma Gamma^*, Y_B^*],[Y_B, P_B1 N P_B1 - 1/4]], N = J J^* (on R1), Y_B = (sqrt3/2) P_B1 J Gamma^*;
   ||Y_B||_HS^2 = tr(P_B1 (N - N^2)).  Same for C (with -sqrt3/2).  tr|Theta^B_A| = D_AB (equal dims 2+m);
   tr|Theta^C_A| = D_AC + (k-2)/4, k = dim C1.
F3 (omega-elimination, m = 1). A 3x3 Hermitian unitary W compressed to the 2-dim L has eigenvalues {+-1, omega}; for
   convex f on [-1,1] and c >= 0: max_omega f(omega) + c sqrt(1-omega^2) <= (f(1)+f(-1))/2 + sqrt(((f(1)-f(-1))/2)^2 + c^2).
Parameter count for a B&B on R56-DUAL after F1-F3: 8 continuous parameters for m = 1 (k8,k9, eps, gamma-direction, e(2), W_B(2)),
   about 11 for m = 2.  Not feasible in this session as a plain bisection (round 6 needed 1e7 boxes for 5 parameters).

### entry 2 (12:40 UTC) checks of the reformulations: check_rg.py (PASS)
36 complex synthetic models (m = 1, 2; dim C1 = 2, 3, 4; eps in [0, 0.249]; builder of round7/check_str.py), all against the
full projectors in dimension d: RG-SYM (5.7e-17), RG-LIN identity/block form/||Y_B||^2/tr|Theta^B_A| = D_AB/
tr|Theta^C_A| = D_AC + (k-2)/4 (<= 8.9e-16), RG-RELAX formulas and constraint (<= 1.0e-14), RG-E (Theta^X_Y + Theta^X_Z = E_X,
tr(P_{X_R}E^2) = 1/4, 1/4, (k-1)/4; <= 2e-14), RG-STAR (Delta_Lu Delta_uL = (3/4)G exact; the operator inequality holds,
min eigenvalue slack >= 7.4e-4 over all models together with the other inequalities), RG-AB (exact coupling trace norm,
1.1e-16; loss bound never violated), omega lemma (20000 random convex instances, min slack 7.6e-9 >= 0).
Statements (all PROVED, short proofs in the final report):
 RG-SYM  P_L Pi_Y P_L = P_L Qh_Y P_L, Qh_Y = (3/4) sum_k phat_k phat_k^* + P_Y1 (Y = B, C).
 RG-LIN  Theta^B_A = P_{B_R} P_L P_{B_R} - P_B1/4 on B_R (dims 2+m) = [[(3/4)Gamma Gamma^*, Y_B^*],[Y_B, P_B1 N P_B1 - 1/4]].
 RG-RELAX D_AY = tr|F_Y^* P_L F_Y - (1/4)(0 (+) 1_{Y1})|, F_Y = [+-(sqrt3/2) phat_1..phat_m, incl. of Y1], minus (k-2)/4 for Y = C;
         constraint Re tr(P_L P_B1 P_C1) + (3/8) tr(P_span(phat) P_L) = -1/8. One relaxed problem for ALL eps >= 0 (eps = 0 is
         the n_t = 7 tail): if min(D_AB, D_AC, D_BC) <= 7/12 holds on RELAX(m), the window is closed for that m.
 RG-E    Theta^X_Y + Theta^X_Z = E_X := P_{X_R} E P_{X_R} on X_R; tr E_X^2 <= 1/4 (X = A, B), <= (|C|-9)/4.
 RG-STAR (3/4) Gamma^*Gamma + Delta_LL^2 <= 3/4 + E_L - G_L on L (Delta = Pi_B - Pi_C compressed, E_L = P_L E P_L, G_L = P_L E^2 P_L).
 RG-AB   tr|[[0,X],[X^*,4X^*X]]| = 2 sum_i sigma_i sqrt(1 + 4 sigma_i^2), so D_AB <= D*_AB + 2 sum_i sigma_i(X) sqrt(1+4sigma_i^2).
 omega lemma (F3 of entry 1).

### entry 3 (12:43 UTC) both ends of the window move: R2G-SMALL' (bottom) and R2G-TOP (top)
R2G-AB / R2G-SMALL' (COMPUTER-ASSISTED via R56-TAIL3LE(0.535) + proved steps). Theta^A_B = (0 (+) H*_B) + [[0,X],[X^*,4X^*X]]
 and the second summand has trace norm exactly 2 sum_i sigma_i sqrt(1+4sigma_i^2) <= (sqrt3/2) sqrt(m eps) sqrt(1 + 3eps/4)
 (blocks [[0,s],[s,4s^2]] after an SVD of X; sum sigma_i^2 = (3/16)eps; Cauchy-Schwarz). This replaces (sqrt3/2)sqrt(m eps) + (3/4)eps
 in R56-LOSS/R56-SMALL. Closure condition (AB; the AC condition (sqrt3/2)sqrt(m eps) <= 29/600 is weaker):
 (3m/4) eps (1 + 3eps/4) <= (29/600)^2.  Roots 0.00310757 (m = 1), 0.00155559 (m = 2); exact rational check (check_top.py):
 eps <= 31/10000 (m = 1) and eps <= 31/20000 (m = 2) satisfy it. Old values 0.0028457, 0.0014863.
R2G-TOP (PROVED + interval arithmetic for one 1-D maximisation). von Neumann's trace inequality applied to the constraint
 tr(N Lam) = -1/8 - (3/8)eps, N = P_R1 P_L P_R1 (spec = {1-g_1, 1-g_2}, g = spec Gamma^*Gamma, g_1+g_2 = eps), Lam = (P_B1P_C1+P_C1P_B1)/2
 (negative eigenvalues -a_j/2, a_j = kappa_j(1-kappa_j)), gives  eps <= (1 - 4q^2)/(4 - 4 dmax^2), q^2 = sum_j (kappa_j-1/2)^2,
 dmax = max_j |kappa_j - 1/2| (old: eps <= (1-4q^2)/3, Prop 3.96(f)). Under D_BC = sum|kappa_j^2 - 1/4| > 7/12 (all B-C degrees <= 3)
 the right side is < 0.1479 (mpmath interval bisection, 357 intervals, max certified bound 0.14789870; numerical max 0.147821 at
 (|d|) = (0.2079, 0.2630)). Old top 0.18484.
 checks (check_top.py): 48 synthetic models: tr(P_LP_B1P_C1) = tr(N Lam) (5.8e-15), spec N = 1 - spec G (8.9e-16), negative eigenvalues of
 Lam = (kappa^2-kappa)/2 (2.4e-16), R2G-TOP never violated (min slack 8.3e-6: nearly tight on extreme models), D_BC formula (3.3e-16).
NUMERICAL guidance (opt_relax.py, local SLSQP on RG-RELAX with free tilt; logs relax_*.log): max-min(D_AB, D_AC, D_BC) =
 0.5236 (m = 1, 2, k = 2) and 0.5269 (m = 1, k = 3), attained at eps = 0; with eps >= 0.003: 0.5228; eps >= 0.03: 0.5158 (m = 1),
 0.5166 (m = 2, at eps = 0.144); eps >= 0.1: 0.5043 at eps = 0.145 (m = 1). So RELAX(m) is numerically < 7/12 with margin >= 0.056
 uniformly in eps: the whole r = 2, n_t in {5,6} window is numerically closed; the obstacle is only a rigorous certificate in 8 (m = 1)
 or ~11 (m = 2) real parameters.

### entry 4 (12:50 UTC) asymmetric reading of the verified tail certificate: R2G-TAILBC(tau1) and the bottom of the window
Observation: ref_bb_iv.cpp (round6/verify-rank2, referee-verified; copied unchanged, cmp-identical, compiled here with its own line
g++ -O2 -ffp-contract=off) takes the drop threshold tau (for D_AB of the tail pair (A*,B*)) and the target for D_AC + D_BC as SEPARATE
arguments. R56-SMALL only used target = 2 tau - 1e-4. Since all B-C degrees <= 3 force D_BC > 7/12, the useful statement is
 R2G-TAILBC(tau1): under the hypotheses of R56-TAIL3LE, NOT (D_AB >= tau1 and D_AC >= tau1 and D_BC >= 7/12)   (tau1 >= 1/2)
which follows from mode 3 with tau = tau1 and target < tau1 + 7/12 for the four sign types (p,p),(r,p),(p,r),(r,r): a negative
definite compression gives D_AC <= 1/2 <= tau1 or D_BC <= 1/2 < 7/12; otherwise the certificate gives D_AC + D_BC <= target <
tau1 + 7/12. (Same reading of the certificate as round7/rank56 entry 2: valid for contractions Q and the inequality constraint.)
Runs (logs bb_other.log, bb_053_rr.log, bb_051.log; box counts = all boxes processed):
 tau1 = 53/100, target 11132/10000: (p,p) 132, (r,p) 794, (p,r) 794 boxes, (r,r) 4835390 boxes (2293493 certified, 127402 dropped,
   0 failed interval checks, max mu 537.2, 95 s): PROVED.
 tau1 = 21/40 (target 11082/10000) and 13/25 (target 11032/10000): cheap types PROVED (134/834/834 and 134/886/886 boxes); (r,r) running.
 tau1 = 51/100 (target 10932/10000) and 1/2 (target 10832/10000): cheap types PROVED (134/996/996 and 148/1240/1240); (r,r) running.
Consequence R2G-SMALL'' (COMPUTER-ASSISTED): with allowance a = 7/12 - tau1, cross-degree >= 4 is forced when
 (3m/4) eps (1 + 3eps/4) <= a^2   (AB loss, R2G-AB; the AC loss (sqrt3/2)sqrt(m eps) <= a is weaker).
 tau1 = 0.53 (a = 4/75): eps <= 0.003781 (m = 1, n_t = 6), eps <= 0.001893 (m = 2, n_t = 5) (exact rational check).
 [if (r,r) closes: 0.525 -> 0.004521/0.002264; 0.52 -> 0.005326/0.002668; 0.51 -> 0.007132/0.003575; 0.50 -> 0.009195/0.004613]
GUIDANCE (opt_relax_bc.py, relaxbc_*.log): with D_BC >= 7/12 imposed, max min(D_AB, D_AC) on RG-RELAX is 0.4920 (eps = 0),
 0.4908 (eps >= 0.003), 0.4880 (eps >= 0.05, at eps = 0.114), 0.4918 (m = 2): margin ~0.09 below 7/12 (vs ~0.06 for the symmetric
 max-min 0.5236). opt_sum.py: max (D_AC + D_BC) given D_AB >= 0.52 is ~1.092 but at a configuration whose B*-compression is negative
 definite (D_BC = 0.35), which the reading above excludes separately.

### entry 5 (12:54 UTC) R2G-TAILBC certified at tau1 = 0.525 and 0.52
 tau1 = 21/40, target 11082/10000, (r,r): PROVED (interval arithmetic), 7302430 boxes, 3503638 certified, 150777 dropped, 0 failed
   interval checks, max mu 537.2, 144.2 s (bb_0525_rr.log).
 tau1 = 13/25, target 11032/10000, (r,r): PROVED (interval arithmetic), 12851006 boxes, 6152787 certified, 275916 dropped, 0 failed
   interval checks, max mu 537.2, 250.5 s (bb_052_rr.log). Cheap types for both: bb_other.log (PROVED).
 => R2G-TAILBC(0.52) (COMPUTER-ASSISTED) and R2G-SMALL'' with a = 19/300: cross-degree >= 4 if (3m/4)eps(1+3eps/4) <= (19/300)^2,
    i.e. eps <= 0.005326 (m = 1, n_t = 6; safe rational 2663/500000) and eps <= 0.002668 (m = 2, n_t = 5; 667/250000).
 Running: (r,r) at tau1 = 0.51 (target 10932/10000), 0.505 (10882/10000), 0.50 (10832/10000); cheap types for all PROVED.

## CONTINUATION (session resumed after external pause)
RESUMED: 2026-12-25 18:08:53 UTC. Working time used before the pause: 12:03:41 -> 12:53:55 (last agent action; the two
B&B processes bb_051/bb_0505 ended by themselves at 13:07/13:08 with TIME LIMIT) = 50 min.  Remaining 40 min.
NEW DEADLINE: 2026-12-25 18:48:40 UTC.
Status of runs launched before the pause: tau1 = 0.51 (r,r): TIME LIMIT at 63803392 boxes; tau1 = 0.505 (r,r): TIME LIMIT at
54341632 boxes; tau1 = 0.50 (r,r): "cannot split" (box too small: not certified). So R2G-TAILBC is certified at 0.53, 0.525, 0.52 only.
Plan: (1) read the setup needed to write complete proofs of RG-*, R2G-*; (2) try one cheap improvement; (3) final report.

### entry 6 (18:20 UTC) resumed: re-checks; tau1 = 0.515 launched
* check_rg.py re-run (check_rg.log, 86 s): all identities PASS (36 models). NOTE: correct form is ||Y_B||_HS^2 = (3/4) tr(P_B1(N - N^2))
  (entry 1/F2 dropped the factor 3/4; the script checks the 3/4 version).
* R2G-AB correction (sharper, same proof): sum_i sigma_i^2 = (3/16) eps and #{sigma_i != 0} <= m give
  2 sum sigma_i sqrt(1+4 sigma_i^2) <= 2 sqrt(3eps/16) sqrt(m + 3eps/4) = sqrt((3/4) eps (m + 3eps/4)); entry 3 wrote
  (sqrt3/2)sqrt(m eps)sqrt(1+3eps/4), which is >= this (equal for m = 1), so all thresholds stated there remain valid.
* ref_bb_iv (cmp-identical to round6/verify-rank2/ref_bb_iv.cpp) mode 3, tau1 = 103/200 = 0.515, target 10982/10000 (< 0.515 + 7/12 =
  1.098333): (p,p) 134, (r,p) 914, (p,r) 914 boxes PROVED (bb_0515_other.log); (r,r) running with 2400 s limit (bb_0515_rr.log).
* Considered and not pursued (time): two-regime proof (needs the eigenvalues of H_C, which the tail B&B eliminates by duality: the
  regime split cannot be expressed in the 5 box parameters for the AC number; for AB alone it gains nothing because the AC loss
  (sqrt3/2)sqrt(m eps) is almost as binding); top end via D_AB (B-side trace bound tr|Theta^B_A| <= (3/4)eps + tr(N P_B1) + 1/2 is too weak).

### entry 7 (18:20 UTC) exact thresholds for R2G-SMALL'' (sharper AB loss sqrt((3/4)eps(m+3eps/4)); AC loss (3/4)m eps <= a^2 implied)
 tau1 = 53/100: eps <= 3781/10^6 (m=1), 947/500000 (m=2);  21/40: 4521/10^6, 1133/500000;  13/25: 2663/500000 = 0.005326 (m=1),
 2671/10^6 = 0.002671 (m=2);  [103/200 if (r,r) closes: 6197/10^6, 3109/10^6].  Exact Fraction checks (inline python, this entry).
 check_top.py re-run in background -> check_top.log (first attempt failed only because 'time' is not an sh builtin).

## FINAL REPORT (written 18:22-18:40 UTC)

### Outcome
Target (a) NOT reached: the rank-two window under "all cross-degrees <= 3" is not closed, but both ends moved.
Target (b) NOT attempted (no time after the window work; no event-level progress).
Setting throughout: positive realization of (10,10,x), x <= 12, A a 10-event context with r = 2, n_t = 7 - m, m in {1,2},
notation of R56-STR (round7/rank56 entry 3): A_R = U_1 (+) L, B_R = span(b_k) (+) B1, C_R = span(c_k) (+) C1, Gamma: L -> C^m,
J = P_R1|L, Gamma^*Gamma + J^*J = 1_L, eps = tr Gamma^*Gamma, X = (sqrt3/4)Gamma, H*_B = P_L P_B1 P_L - 1/4, H_C = P_L Pi_C P_L - 1/4,
kappa_1, kappa_2 the principal cosines of (B1, C1), D_AB = tr|Theta_AB| etc.
 window before (round 7): 0.0028457 < eps < 0.18484 (m = 1), 0.0014863 < eps < 0.18484 (m = 2).
 window now:              0.005326  < eps < 0.1479   (m = 1), 0.002671  < eps < 0.1479   (m = 2)
 (bottom: R2G-TAILBC(13/25) + R2G-AB; top: R2G-TOP.)

### Claims
R2G-TAILBC   COMPUTER-ASSISTED (tau1 = 53/100, 21/40, 13/25; referee-verified interval code, unchanged)
R2G-AB       PROVED
R2G-SMALL2   COMPUTER-ASSISTED (bottom of the window)
R2G-TOP      PROVED (inequality) + COMPUTER-ASSISTED (1-D interval maximisation, mpmath)
R2G-WINDOW   COMPUTER-ASSISTED (combination)
RG-SYM, RG-LIN, RG-RELAX, RG-OMEGA  PROVED (reformulations for a future B&B)
R2G-NUM      NUMERICAL;  RK2-56DEG (window closed) CONJECTURE.
Full statements and proofs: returned CLAIMS structure (identical text); checks: check_rg.py (check_rg.log), check_top.py
(check_top.log), bb_*.log (box counts), entry 7 (exact thresholds).

### Remaining sub-cases ((10,10,x), x <= 12, positive, all cross-degrees <= 3)
 n_t = 8, 7: excluded (Thm 3.76(a); Cor 3.85, Thm 3.99).
 n_t = 6, some 10-event context of rank 2: open only for 0.005326 < eps < 0.1479.
 n_t = 5, some 10-event context of rank 2: open only for 0.002671 < eps < 0.1479.
 n_t = 6 with r_A = r_B = 3; n_t = 5 with ranks in {3,4}; n_t <= 4 (ranks >= 3): open (tail method needs 3.90(a) above 0.661).

### entry 8 (18:20 UTC) R2G-TAILBC certified at tau1 = 0.515
 tau1 = 103/200, target 10982/10000, (r,r): PROVED (interval arithmetic), 30670308 boxes, 14814565 certified, 523789 dropped, 0 failed
 interval checks, max mu 720.6, 516.1 s (bb_0515_rr.log); cheap types PROVED (bb_0515_other.log: 134/914/914 boxes).
 => R2G-SMALL2 with a = 7/12 - 103/200 = 41/600: eps <= 6197/10^6 = 0.006197 (m = 1, n_t = 6), eps <= 3109/10^6 = 0.003109 (m = 2,
    n_t = 5) (exact check entry 7).  WINDOW NOW: 0.006197 < eps < 0.1479 (m = 1), 0.003109 < eps < 0.1479 (m = 2).
 Launched (1650 s limits): (r,r) at tau1 = 0.51 (target 10932/10000) -> bb_051_rr_long.log; tau1 = 41/80 = 0.5125 (target
 10957/10000 < 0.5125 + 7/12 = 1.095833) -> bb_05125_rr.log; cheap types 0.5125 -> bb_05125_other.log.
 (The final-report block above was written before this run finished; its bottom values 0.005326/0.002671 are superseded by
  0.006197/0.003109.)

### Full statements and proofs (final; bottom values updated by entry 8)

R2G-TAILBC(tau1) [COMPUTER-ASSISTED; tau1 in {53/100, 21/40, 13/25, 103/200}]. Let A*, B* be 2-dim subspaces of C^d, 0 <= Q <= 1
 Hermitian with Re tr(P_A* P_B* Q) <= -1/8; D_AB = tr|P_A*P_B*P_A* - P_A*/4| (= sum_j |k_j^2 - 1/4|, k_j principal cosines),
 D_AC = tr|P_A* Q P_A* - P_A*/4|, D_BC = tr|P_B* Q P_B* - P_B*/4|. Then NOT (D_AB >= tau1 and D_AC >= tau1 and D_BC >= 7/12).
 Proof. Suppose all three hold. W_A := sign(P_A*QP_A* - P_A*/4) on A* (sign 0 := +1), W_B likewise on B*. If W_A = -1 then
 D_AC = 1/2 - tr(P_A*Q) <= 1/2 < tau1; if W_B = -1 then D_BC <= 1/2 < 7/12. So W_A, W_B are of type p (= +1) or r (a reflection).
 For mu >= 0 and Lam = P_A*P_B* + P_B*P_A* (tr(Lam Q) = 2 Re tr(P_A*P_B*Q) <= -1/4):
   D_AC + D_BC = tr((W_A+W_B)Q) - (tr W_A + tr W_B)/4 <= tr(W_A + W_B - mu Lam)_+ - mu/4 - (tr W_A + tr W_B)/4      (*)
 (tr(MQ) <= tr M_+ for 0 <= Q <= 1). The four types (p,p),(r,p),(p,r),(r,r) are exactly what ref_bb_iv mode 3 covers: 5 box
 parameters (theta8, theta9 in [0, pi/4], k_j = cos 2theta_j; the reflection angles of W_A (t, phi) and of W_B (t')), all symmetry
 reductions and the W-variation error bound as verified by the referee for R56-TAIL3LE (round7/rank56 entry 2; verify-rank56).
 tau enters ONLY the drop rule "interval upper bound of sum_j |k_j^2-1/4| < tau.lo" (line 54), target ONLY the acceptance test
 t.hi <= target.lo (line 75). Every other drop is a proved infeasibility (k8 > k9: relabelling; sum k_j(1-k_j) < 1/4: then
 tr(Lam Q) >= -sum k_j(1-k_j) > -1/4 since the negative eigenvalues of Lam are -k_j(1-k_j)). Each accepted box carries mu > 0 (the
 search only multiplies the start value 1 by positive factors 1.6^(+-1/2^j), or sets 1e-3; mu >= 0 is all that (*) and
 -mu Lam <= -mu diag(Lam_low) need) and
 Z with interval-LDL*-proved Z > 0, Z - M > 0 (M = W_A(c) + W_B(c) - mu diag(Lam_low)), so (*) <= tr Z - mu/4 - offset + err <= target
 on the box. "PROVED" = stack emptied with every box dropped or accepted. Runs: tau1 = 53/100 target 11132/10^4: (r,r) 4835390 boxes;
 21/40, 11082/10^4: 7302430; 13/25, 11032/10^4: 12851006; 103/200, 10982/10^4: 30670308 boxes (14814565 certified, 523789 dropped,
 0 failed, 516 s); cheap types 132-1240 boxes each. In each case target < tau1 + 7/12, so D_AC + D_BC <= target contradicts
 D_AC + D_BC >= tau1 + 7/12. QED.  Library assumption: glibc cos, sin, sqrt with error < 4e-16 (inflated by 4.5e-16), IEEE double,
 outward rounding emulated by dn/up (relative EPS + 1e-300), compiled g++ -O2 -ffp-contract=off (no FMA contraction).

R2G-AB [PROVED]. For an m x 2 matrix X (m <= 2) with singular values sigma_i: tr|[[0,X],[X^*,4X^*X]]| = 2 sum_i sigma_i sqrt(1+4sigma_i^2).
 Hence (R56-STR(d), X = (sqrt3/4)Gamma, sum sigma_i^2 = 3eps/16, rank X <= m):
   D_AB <= D*_AB + 2 sum_i sigma_i sqrt(1+4sigma_i^2) <= D*_AB + sqrt((3/4) eps (m + 3eps/4)).
 Proof. SVD X = sum_{i<=s} sigma_i e_i f_i^*; the matrix acts on the orthogonal planes span(e_i (+) 0, 0 (+) f_i) as [[0,s_i],[s_i,4s_i^2]]
 and is 0 elsewhere; det = -s_i^2 < 0, trace 4s_i^2, eigenvalues 2s_i^2 +- s_i sqrt(1+4s_i^2) of opposite signs, trace norm
 2 s_i sqrt(1+4s_i^2). Theta_AB = (0 (+) H*_B) + [[0,X],[X^*,4X^*X]] and the triangle inequality give the first bound; Cauchy-Schwarz
 sum s_i sqrt(1+4s_i^2) <= (sum s_i^2)^(1/2) (s + 4 sum s_i^2)^(1/2) = (3eps/16)^(1/2) (s + 3eps/4)^(1/2), s <= m. QED
 (Sharper than R56-LOSS's 2||X||_1 + (3/4)eps.) Check: check_rg.py 'RG-AB exact trace norm' 1.1e-16 and loss inequality (36 models).

R2G-SMALL2 [COMPUTER-ASSISTED]. Positive realization of (10,10,x), x <= 12; A a 10-event context with r = 2, n_t = 7 - m in {5,6}.
 If (3/4) eps (m + 3eps/4) <= (7/12 - tau1)^2 for some certified tau1, some cross-degree is >= 4. With tau1 = 103/200: eps <= 6197/10^6
 (m = 1) and eps <= 3109/10^6 (m = 2) suffice (exact rational check).
 Proof. Assume all cross-degrees <= 3. Prop 3.90(a) for (A,B), (A,C) (base A) and (B,C) (base B, |B| = 10): D_AB, D_AC, D_BC > 7/12
 (R56-STR(d),(e)). R56-RED: (L, B1, Pi_C) satisfies the hypotheses of R2G-TAILBC with numbers D*_AB, D*_AC, D_BC. By R2G-AB,
 D*_AB > 7/12 - sqrt((3/4)eps(m+3eps/4)) >= tau1; by R56-LOSS, D*_AC > 7/12 - (sqrt3/2)sqrt(m eps) >= tau1 (as (3/4)m eps <= the left
 side <= a^2). Contradiction with R2G-TAILBC(tau1). QED

R2G-TOP [PROVED inequality; COMPUTER-ASSISTED numerical value]. Setting of R56-STR, |B| = 10 (any realization), d_j = kappa_j - 1/2,
 q^2 = d_1^2 + d_2^2, y = max|d_j|, x = min|d_j|. Then eps (1 - y^2) <= 1/4 - q^2. If D_BC = sum_j |kappa_j^2 - 1/4| > 7/12 (e.g. all
 B-C degrees <= 3, Prop 3.90(a) with base B) then eps < 0.1479 (old: 0.18484, Prop 3.96(g)).
 Proof. Lam := (P_B1P_C1 + P_C1P_B1)/2 lives on R1; with principal vectors beta_j in B1, gamma_j in C1 (<beta_i|gamma_j> = delta_ij kappa_j,
 the rest of C1 orthogonal to B1), Lam = (1/2) sum_j kappa_j(beta_j gamma_j^* + gamma_j beta_j^*), block diagonal on the orthogonal
 planes span(beta_j, gamma_j), eigenvalues kappa_j(1+kappa_j)/2 and -a_j/2, a_j = kappa_j(1-kappa_j) = 1/4 - d_j^2. N := P_R1 P_L P_R1|R1
 = JJ^* has the nonzero spectrum of J^*J = 1 - Gamma^*Gamma: 1-g_1 >= 1-g_2 >= 0, g_1 <= g_2, g_1+g_2 = eps. R56-STR(c):
 tr(N Lam) = Re tr(P_L P_B1 P_C1) = -1/8 - 3eps/8. von Neumann: tr(N Lam) >= (1-g_1)(-a_max/2) + (1-g_2)(-a_min/2), a_max = 1/4 - x^2,
 a_min = 1/4 - y^2. So 1/4 + 3eps/4 <= (2-eps)/4 - (1-g_1)x^2 - (1-g_2)y^2, i.e. (1-g_1)x^2 + (1-g_2)y^2 <= 1/4 - eps; the left side is
 >= q^2 - (g_1+g_2)y^2 = q^2 - eps y^2. For the value: |kappa^2 - 1/4| = |d||1+d| <= |d|(1+|d|), so x + x^2 + y + y^2 > 7/12, with
 0 <= x <= y <= 1/2, and eps <= f(x,y) = (1-4x^2-4y^2)/(4-4y^2) = 1 - (3+4x^2)/(4-4y^2), decreasing in x and y. x <= y forces
 2(y+y^2) >= 7/12, y >= y0. mpmath interval bisection (80 bits, outward rounding) on y in [y0 - 1e-12, 1/2]: on [lo,hi], x >= xmin(7/12
 - hi - hi^2) (xmin(c) = (-1+sqrt(1+4c))/2, increasing in c), so f <= f(xl, lo); 357 intervals, all < 0.1479 (max certified 0.1478987;
 numerical max 0.147821 at y = 0.26299, x = 0.20794). QED
 Checks (check_top.py / check_top.log): 48 synthetic models (m = 1,2; dim C1 = 2,3,4; eps in [0, 0.25)): tr(P_LP_B1P_C1) = tr(N Lam)
 (5.8e-15), spec N = 1 - spec G (8.9e-16), negative eigenvalues of Lam (2.4e-16), inequality never violated (min slack 8.3e-6),
 D_BC formula (3.3e-16).

R2G-WINDOW [COMPUTER-ASSISTED]. (10,10,x), x <= 12, positive, all cross-degrees <= 3, a 10-event context with r = 2, n_t = 7 - m:
 then 0.006197 < eps < 0.1479 (m = 1) and 0.003109 < eps < 0.1479 (m = 2). (R2G-SMALL2 with tau1 = 103/200; R2G-TOP.)

RG-SYM, RG-LIN, RG-RELAX [PROVED]: see the returned claims (proofs from R56-STR(a)-(e); checks check_rg.py, <= 1e-14).
RG-OMEGA [PROVED]: f convex on [-1,1], c >= 0: max_w f(w) + c sqrt(1-w^2) <= (f(1)+f(-1))/2 + sqrt(((f(1)-f(-1))/2)^2 + c^2)
 (f(w) <= alpha + beta w by convexity, then Cauchy-Schwarz); and a 3x3 Hermitian unitary compressed to a 2-dim subspace has one
 eigenvalue +-1 (interlacing; two of its three eigenvalues coincide). Check: 20000 random instances (min slack 7.6e-9).

RG-SYM [PROVED]. For l, l' in L: <l'|Pi_Y|l> = <l'|Qh_Y|l>, Qh_Y = (3/4) P_span(phat_k: k > n_t) + P_Y1 (Y = B, C). Hence
 H_B = (3/4)Gamma^*Gamma + J^*P_B1J - 1/4 and H_C = (3/4)Gamma^*Gamma + J^*P_C1J - 1/4: B and C enter the LL-blocks symmetrically.
 Proof. L subset R and Pi_B|R = sum b_k b_k^* + P_B1 (R56-STR(a)); <b_k|l> = (sqrt3/2)<phat_k|l>, <c_k|l> = -(sqrt3/2)<phat_k|l> (l perp u_k).
RG-LIN [PROVED]. On B_R = span(b_k) (+) B1: Theta_BA := Pi_BPi_APi_B - Pi_B/4 - (3/4)P equals P_BR P_L P_BR - P_B1/4, vanishes off B_R,
 = [[(3/4)Gamma Gamma^*, Y_B^*],[Y_B, P_B1 N P_B1 - 1/4]], Y_B = (sqrt3/2)P_B1 J Gamma^*, ||Y_B||_HS^2 = (3/4)tr(P_B1(N - N^2)), N = JJ^*;
 tr|Theta_BA| = D_AB; likewise on C_R: Theta_CA = P_CR P_L P_CR - P_C1/4, tr|Theta_CA| = D_AC + (k-2)/4 (k = dim C1).
 Proof. Off B_R: Theta_BA psi = 0; on a B-line b of a trine plane Pi_BPi_Ab = b/4. R reduces Pi_A, Pi_A|R = P_U1 + P_L; <b_j|u_k> = delta_jk/2,
 B1 perp U_1, so P_BR P_U1 P_BR = (1/4) sum b_k b_k^*, which cancels against -(1/4)P_BR except on B1. Entries: <b_j|P_L|b_k> =
 (3/4)(Gamma Gamma^*)_jk, <beta|P_L|b_k> = (sqrt3/2)<beta|J Gamma^* e_k>, <beta|P_L|beta'> = <beta|N|beta'> (beta in B1; <beta|l> = <beta|Jl>);
 Y_BY_B^* = (3/4)P_B1 J(1 - J^*J)J^*P_B1. With K = P_AR P_BR: Theta_AB|A_R = KK^* - 1/4, Theta_BA|B_R = K^*K - 1/4, equal dimensions m + 2,
 equal spectra. For C, dim C_R = m + k adds k - 2 eigenvalues -1/4.
RG-RELAX [PROVED]. With F_B(z, beta) = (sqrt3/2) sum_k z_k phat_k + beta, F_C(z, gamma) = -(sqrt3/2) sum_k z_k phat_k + gamma (on C^m (+) Y1):
 D_AB = tr|F_B^* P_L F_B - (1/4)(0 (+) 1_B1)|, D_AC = tr|F_C^* P_L F_C - (1/4)(0 (+) 1_C1)| - (k-2)/4, D_BC = tr|P_B1P_C1P_B1 - P_B1/4|,
 constraint Re tr(P_L P_B1 P_C1) + (3/8) tr(P_L P_span(phat)) = -1/8, eps = tr(P_L P_span(phat)). (eps = 0 is the n_t = 7 tail.)
 Proof. V_B(z, beta) = sum z_k b_k + beta is unitary onto B_R and P_L V_B = P_L F_B (P_L b_k = (sqrt3/2)P_L phat_k), so V_B^*Theta_BA V_B =
 (P_LF_B)^*(P_LF_B) - (1/4)(0 (+) 1); RG-LIN; R56-STR(b),(c).
 Checks for RG-SYM/LIN/RELAX: check_rg.py (36 complex synthetic models, m = 1,2, dim C1 = 2,3,4, eps in [0, 0.249]; full projectors in
 dimension d): all identities <= 1.0e-14.

R2G-NUM [NUMERICAL, guidance; local SLSQP on RG-RELAX, logs relax*.log]: max-min(D_AB, D_AC, D_BC) = 0.5236 (m = 1, 2; k = 2), 0.5269
 (m = 1, k = 3), at eps = 0; eps >= 0.003: 0.5228; eps >= 0.03: 0.5158 (m = 1), 0.5166 (m = 2); eps >= 0.1: 0.5043 (m = 1). With D_BC >= 7/12
 imposed: max min(D_AB, D_AC) = 0.4920 (eps = 0), 0.4908 (eps >= 0.003), 0.4880 (eps >= 0.05), 0.4918 (m = 2). Window numerically closed
 with margin >= 0.056 (>= 0.09 in the asymmetric form).

### Dead ends (this direction)
* Lowering tau1 further with the unchanged 5-parameter certificate: tau1 = 0.51 and 0.505 exceeded 900 s (63.8M / 54.3M boxes);
  tau1 = 0.50 stops with "cannot split" (no certificate). Even tau1 = 0.50 would give only eps <= 0.0092 (m = 1): the uniform-perturbation
  method is capped near eps ~ 0.01, far below the top 0.148 (confirms the round-7 dead end).
* Two-regime argument: the near-half-cosine condition for the AC number concerns eigenvalues of H_C, which are not parameters of the tail
  B&B (Q is dualized away); splitting only by the AB cosines gains nothing because the AC loss (sqrt3/2)sqrt(m eps) is almost as binding.
* Top end by crude trace bounds (tr|Theta_BA| <= (3/4)eps + tr(N P_B1) + 1/2; tr|H_C| <= max(s, 1/2 - s), s = -tr H_C, plus coupling
  loss): useless above eps ~ 0.01. R2G-TOP is the exact consequence of (constraint, D_BC): tight for m = 1 (g_1 = 0) and the relaxation
  |d|(1+d) <= |d|(1+|d|) is tight at the optimum; further progress at the top needs D_AB or D_AC.

### Next ideas
1. B&B on R56-DUAL with Q = P_C1 dualized: for m = 1 the data are the principal angles of (J(L), B1), the tilt direction n_2 in J(L)
   (N = n_1n_1^* + (1-eps)n_2n_2^*, Y_C = -(sqrt3/2)sqrt(eps(1-eps)) P_C1 n_2), eps in [0.0062, 0.148], the sign of Theta_AC (one +-1
   eigenvalue on L by RG-OMEGA's interlacing, omega eliminated by RG-OMEGA) and W_B: about 8 parameters.
2. Stability version of von Neumann in R2G-TOP: near the top ran N must lie near the span of the minus-vectors of the (B1, C1) pairs,
   where P_C1 is almost scalar (~0.13): then H_C ~ diag(-0.12, -0.03) and D_AC ~ 0.47 < 7/12; might lower the top to ~0.1-0.13.
3. Symmetric subcase r_A = r_B = 2, n_t = 6 (both 10-event contexts tilted; two tilts in one constraint).
4. Target (b) untouched: needs event-level arguments (def < 2/9 with a margin under degrees <= 3).

### entry 9 (18:38 UTC) final status
 Exact thresholds prepared for tau1 = 41/80 (eps <= 104/15625 = 0.006656, m = 1; 167/50000 = 0.00334, m = 2) and 51/100 (1783/250000 =
 0.007132; 179/50000 = 0.00358): they become valid ONLY if bb_05125_rr.log / bb_051_rr_long.log end with PROVED (both still running at
 18:38, 1650 s limit, i.e. not yet certified; nothing is claimed for them).
 FINAL WINDOW (claimed): 0.006197 < eps < 0.1479 (m = 1, n_t = 6), 0.003109 < eps < 0.1479 (m = 2, n_t = 5), under all cross-degrees <= 3.
 Files: NOTES.md; check_rg.py/.log; check_top.py/.log; ref_bb_iv_copy.cpp (cmp-identical to round6/verify-rank2/ref_bb_iv.cpp) and
 binary ref_bb_iv; bb_053_rr.log, bb_0525_rr.log, bb_052_rr.log, bb_0515_rr.log, bb_other.log, bb_0515_other.log, bb_05125_other.log
 (certificates); bb_051.log, bb_0505.log, bb_050_rr.log (inconclusive); opt_relax.py, opt_relax_bc.py, opt_sum.py, opt_sum2.py with
 relax*.log, sum*.log (guidance).
END OF REPORT (18:38 UTC).

### entry 10 (18:43 UTC) R2G-TAILBC certified at tau1 = 41/80 = 0.5125 -> final window
 tau1 = 41/80, target 10957/10000 (< 0.5125 + 7/12 = 1.095833), (r,r): PROVED (interval arithmetic), 74931328 boxes, 36126844 certified,
 1342020 dropped, 0 failed interval checks, max mu 720.6, 1336.5 s (bb_05125_rr.log); cheap types PROVED (bb_05125_other.log: 134/966/966).
 => R2G-SMALL2 with a = 17/240: eps <= 104/15625 = 0.006656 (m = 1, n_t = 6), eps <= 167/50000 = 0.00334 (m = 2, n_t = 5) (entry 9 check).
 FINAL WINDOW (claimed, supersedes entries 8/9): 0.006656 < eps < 0.1479 (m = 1), 0.00334 < eps < 0.1479 (m = 2).
 tau1 = 0.51 (bb_051_rr_long.log) still running at 18:43 with its 1650 s limit: nothing claimed.
