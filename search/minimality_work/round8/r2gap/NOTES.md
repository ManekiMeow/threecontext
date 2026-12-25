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
