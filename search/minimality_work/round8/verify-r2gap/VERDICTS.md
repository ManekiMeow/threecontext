# Referee verdicts for direction r2gap (round 8)

Start: 2026-12-25 18:45:05 UTC. Deadline: 2026-12-25 19:45:05 UTC (60 minutes).

Verdicts are appended as soon as they are reached.

Files read: CONTEXT2.md, CONTEXT7.md, CONTEXT8.md (CONTEXT3-6 only as far as cited), round8/r2gap/NOTES.md (entries 1-10 and final
report), round7/rank56/NOTES.md entries 1-4 (R56-STR, R56-RED, R56-LOSS), round7/verify-rank56/VERDICTS.md, ref_bb_iv_copy.cpp (all 99 lines).
My scripts: ref_r2g.py (identities on the round-7 referee's INDEPENDENT builder verify-rank56/ref_str.py: random unitary, every
object recomputed from the projectors), ref_top.py (exact-rational re-computation of the R2G-TOP maximum, exact thresholds, random
von Neumann test, constrained hunt), ref_bb_iv_v (round6/verify-rank2/ref_bb_iv.cpp compiled here with g++ -O2 -ffp-contract=off).
Test realizations: as recorded by the round-7 referee (rlz.py, 21 realizations), no 10-event context has r = 2, so every claim of
this direction is vacuous on them; synthetic subspace models are the only test bed.

## R2G-AB -- CORRECT (18:53 UTC)
Re-derived. SVD X = sum s_i e_i f_i^*: on span(e_i (+) 0, 0 (+) f_i) the matrix acts as [[0,s_i],[s_i,4s_i^2]] (X^*e_i = s_i f_i,
X f_i = s_i e_i, X^*X f_i = s_i^2 f_i), and it is 0 on (ran X)^perp (+) (ker X): eigenvalues 2s^2 +- s sqrt(1+4s^2), trace norm
2 s sqrt(1+4s^2). R56-STR(d): Theta_AB = (0 (+) H*_B) + this block, so the first bound is the triangle inequality. Cauchy-Schwarz:
sum s_i sqrt(1+4s_i^2) <= (sum s_i^2)^(1/2) (s + 4 sum s_i^2)^(1/2), sum s_i^2 = ||X||_HS^2 = (3/16) eps, s = rank X = rank Gamma <= m
(R56-LOSS). Equality for m = 1. Checks (ref_r2g.py, 24 independent rotated models): exact trace norm 2.2e-16; D_AB - D*_AB -
2 sum s sqrt(1+4s^2) <= -5.3e-4; second bound max(lhs - rhs) = 0 (equality case m = 1).

## R2G-TOP-INEQ -- CORRECT (18:53 UTC)
Re-derived every step. Lam = (P_B1P_C1 + P_C1P_B1)/2 = (1/2) sum_j kappa_j (beta_j gamma_j^* + gamma_j beta_j^*) (the part of C1
orthogonal to B1 drops out); on span(beta_j, gamma_j) (mutually orthogonal planes) beta +- gamma are eigenvectors with eigenvalues
kappa(1+kappa)/2 and -kappa(1-kappa)/2. N = P_R1 P_L P_R1|R1 = JJ^* (for r in R1, <l|r> = <Jl|r>), nonzero spectrum 1 - g_i.
tr(P_L Lam) = Re tr(P_L P_B1 P_C1) (cyclicity), = tr(N Lam) (Lam lives in R1), = -1/8 - 3eps/8 (R56-STR(c), verified in round 7).
von Neumann (lower form, decreasing eigenvalues of N against increasing eigenvalues of Lam; N has only two nonzero eigenvalues, the
two smallest eigenvalues of Lam are -a_max/2 <= -a_min/2 <= 0) gives 1/4 + 3eps/4 <= (1-g_1)a_max + (1-g_2)a_min; with
a = 1/4 - d^2 and g_1 x^2 + g_2 y^2 <= eps y^2 the claim follows; 1 - y^2 >= 3/4 gives Prop 3.96(f).
Checks: ref_r2g.py (24 independent rotated models; the von Neumann step on all, the final inequality on the 12 with the constraint
imposed): never violated. ref_top.py: von Neumann step on 20000 random configurations (no constraint), max(lhs - rhs) = -0.075;
constrained SLSQP hunt for max of eps(1-y^2) - (1/4 - q^2) under Re tr(P_L P_B1 P_C1) + 3eps/8 = -1/8 (30 starts, m = 1, 2,
k = 2, 3, 4): best 8e-12 (= 0 within the 1e-8 constraint tolerance; attained with x = y, eps = 0.23): the inequality is TIGHT and
never violated.

## R2G-TOP -- CORRECT (18:53 UTC)
|kappa^2 - 1/4| = |d||1+d| <= |d|(1+|d|); f = (1-4x^2-4y^2)/(4-4y^2) = 1 - (3+4x^2)/(4-4y^2) decreases in x and y (y <= 1/2);
for fixed y the smallest feasible x is xmin(7/12 - y - y^2) (or 0), and x <= y forces y >= y0 = (-1+sqrt(13/6))/2; on [lo,hi]
f <= f(xmin(c(hi)), lo) since c is decreasing and xmin increasing. The method is rigorous.
Independent re-computation in EXACT rational arithmetic (ref_top.py; rational lower bounds of the square roots by integer sqrt,
rational lower bound of y0): 357 intervals, all upper bounds < 0.1479, largest 0.1478986955 (same as the attack's mpmath run);
numerical max on the curve 0.1478209 at y = 0.26299, x = 0.20794 (reproduced). D_BC = sum_j |kappa_j^2 - 1/4| (eigenvalues of
P_B1P_C1P_B1 on the 2-dim B1 are kappa_j^2) checked to 4.7e-15. Under all B-C degrees <= 3, Prop 3.90(a) with base B (|B| = 10)
gives D_BC = tr|Theta_BC| > 7/12 (R56-STR(e)), as accepted by the round-7 referee. So eps < 0.1479 (no library assumption needed now).

## RG-SYM -- CORRECT (18:53 UTC)
L in R, Pi_Y|R = sum_k y_k y_k^* + P_Y1 (R56-STR(a)); for l perp u_k: <b_k|l> = (sqrt3/2)<phat_k|l>, <c_k|l> = -(sqrt3/2)<phat_k|l>,
so <l'|Pi_Y|l> = (3/4) sum_k <l'|phat_k><phat_k|l> + <l'|P_Y1|l> (phat_k orthonormal: <p_j|p_k> = (3/4)delta_jk), i.e.
(3/4)<Gamma l'|Gamma l> + <Jl'|P_Y1|Jl>. Presentation defect only: the JSON proof contains the garbled fragment "<J... no: it equals
<Gamma l'|Gamma l>"; the mathematics is right. Checks (ref_r2g.py): <= 8.9e-16. NB: "H_B" here is P_L Pi_B P_L - 1/4 = 4X^*X + H*_B
of R56-STR(d), not H*_B.

## RG-LIN -- CORRECT (18:53 UTC)
Re-derived: off B_R (psi, the B-lines of the trine planes, S_B^perp) Theta_BA = 0 (Pi_B Pi_A b = b/4 on a trine B-line since the T_k
reduce Pi_A); on B_R, Pi_A|R = P_U1 + P_L and P_BR u_k = b_k/2 (<b_j|u_k> = delta_jk/2, B1 perp U_1), so P_BR P_U1 P_BR =
(1/4) sum b_k b_k^*; entries (3/4)Gamma Gamma^*, (sqrt3/2) P_B1 J Gamma^*, P_B1 N P_B1; ||Y_B||_HS^2 = (3/4) tr(P_B1 J(1-J^*J)J^*P_B1)
= (3/4)tr(P_B1(N - N^2)) (the factor 3/4 is right in the JSON; NOTES entry 1 had dropped it, entry 6 corrected it).
KK^* - 1/4 on A_R and K^*K - 1/4 on B_R (K = P_AR P_BR) have equal spectra since dim A_R = dim B_R = m + 2; for C, k - 2 extra
eigenvalues -1/4. Checks (ref_r2g.py, independent rotated models): full-matrix identities 1.4e-11 / 5.2e-11 (subspace
recomputation from the rotated projectors with 1e-9 rank tolerances; all intrinsic identities <= 1.1e-15), block form 1.1e-15,
||Y_B||^2 2.1e-16, tr|Theta_BA| = D_AB 6.7e-16, tr|Theta_CA| = D_AC + (k-2)/4 1.0e-15.

## RG-RELAX -- CORRECT (18:53 UTC)
V_B(z, beta) = sum z_k b_k + beta is an isometry onto B_R and P_L b_k = (sqrt3/2)P_L phat_k (P_L u_k = 0), so
V_B^* Theta_BA V_B = F_B^* P_L F_B - (1/4)(0 (+) 1_B1); with RG-LIN this gives the D_AB, D_AC formulas; constraint = R56-STR(b),(c).
It is an exact reformulation in the setting of R56-STR (the "relaxation" is only that, for the later optimisation, L, B1, C1 are
treated as free). Checks (ref_r2g.py): D_AB formula 2.7e-15, D_AC formula 5.4e-15, constraint on the imposed models 5.7e-15.

## RG-OMEGA -- CORRECT (18:55 UTC)
(i) chord bound f(w) <= alpha + beta w on [-1,1] (convexity), then beta w + c sqrt(1-w^2) <= sqrt(beta^2 + c^2) (Cauchy-Schwarz).
(ii) the three eigenvalues of a 3x3 Hermitian unitary lie in {+-1}, two coincide, and interlacing (lambda_1 >= mu_1 >= lambda_2 >=
mu_2 >= lambda_3) pins mu_1 = 1 or mu_2 = -1. The application remark is justified: for m = 1, W_LL = s e e^* + omega e' e'^*
(s = +-1), so in R56-DUAL 2||X(1 - W_LL^2)^(1/2)||_1 = 2||X e'|| sqrt(1 - omega^2) and the remaining terms (tr(...)_+ of an affine
function of omega, plus affine terms) are convex in omega. Checks (ref_omega.py): 6000 random convex f from three families
(tr(M0 + wM1)_+ + aw, max of affine, quadratic + |w - w0|), min(rhs - lhs) = 2.1e-12 >= 0 (grid); 20000 random compressions:
some eigenvalue is +-1 to 1.8e-15.

## R2G-TAILBC -- logic re-derived; certificate re-run at 103/200 CONFIRMED (19:03 UTC); 41/80 re-run in progress
Code: ref_bb_iv_copy.cpp is byte-identical to round6/verify-rank2/ref_bb_iv.cpp (cmp; md5 bae9b37b...), the code verified in
round 6 and re-read for the contraction/inequality scope in round 7. I re-read all 99 lines again:
 * tau_ occurs only in the drop rule of line 54 (P.dmax < tau_.lo, dmax = up(d8 + d9) an outward upper bound of
   sum_j |k_j^2 - 1/4| over the box: |k^2 - 1/4| is monotone-then-monotone in k >= 0, so its max is at an endpoint); target occurs
   only in the acceptance test t.hi <= target.lo (line 75) and in the search heuristic tg (line 81). So mode 3 with (tau, target)
   proves: for types (p,p), (r,p), (p,r), (r,r) and every configuration with D_AB >= tau satisfying the constraint,
   D_AC + D_BC <= target, by the dual bound (*) (Step 2 of the proof, re-derived: tr((W_A+W_B)Q) = tr((W_A+W_B-mu Lam)Q) +
   mu tr(Lam Q) <= tr(...)_+ - mu/4 for mu >= 0, 0 <= Q <= 1, tr(Lam Q) = 2Re tr(P_A P_B Q) <= -1/4).
 * I re-checked the W-variation error (not only cited): for fixed (t, phi), W(theta) = U W(c) U^* with U = exp(iK) block
   rotations by delta_8, delta_9; tr(UWU^* - W)_+ = ||UWU^* - W||_1/2 <= (1/2) int ||[K, W_s]||_1 <= ||K P_A||_1 <= sqrt(2)
   ||K P_A||_HS = sqrt(2(delta_8^2 + delta_9^2)), the code's nop*sqrt(2(h0^2+h1^2)); t-variation: 2 sin(angle) <= h2; phi-variation:
   2 sin(angle) = 2 sin t |sin(dphi/2)| <= sm*h4 (sm >= max sin t on the box). Phase reductions: block-8 phase fixes phi_B = 0
   (and phi_A = 0 when one type is p, as the code does with np = 1), conjugation gives phi_A in [0, pi]; t, t' in [0, pi] cover
   all reflections of a 2-plane. Lam diagonal in the fixed basis, Lam_low <= Lam entrywise (k(1+k) increasing, max k(1-k) at
   1/2 or at an endpoint); interval LDL* encloses every Hermitian matrix of the enclosure.
 * Type -1 is excluded by D_AC >= tau1 > 1/2 and D_BC >= 7/12 > 1/2 (a negative definite compression has trace norm
   1/2 - tr(PQP) <= 1/2). Every target is below tau1 + 7/12 (11132 < 11133.3, 11082 < 11083.3, 11032 < 11033.3, 10982 < 10983.3,
   10957 < 10958.3, in units of 1e-4), so the conclusion follows.
 * The statement is monotone in tau1 (larger tau1 = smaller hypothesis set), so the certificate at 103/200 already implies the
   cases 13/25, 21/40, 53/100.
Re-runs with my own compile (g++ -O2 -ffp-contract=off of the round-6 source): (p,p), (r,p), (p,r) at 41/80 and 103/200: PROVED with
box counts 134/966/966 and 134/914/914 (identical to the attack's logs). (r,r) at 103/200: "PROVED (interval arithmetic), boxes
30670308, certified 14814565, dropped 523789, interval check failed and split 0, max mu 720.6, 521.4s" (v_0515_rr.log), identical
counts to bb_0515_rr.log. Sanity hunt (ref_hunt_bc.py, general complex contraction Q on C^4, inequality constraint, D_BC >= 7/12
imposed, 12 SLSQP starts): max min(D_AB, D_AC) = 0.50188 (D_BC = 7/12, constraint active) -- below 41/80 = 0.5125 but above 1/2,
which explains why the attack's tau1 = 0.50 run had to fail ("cannot split": the statement is FALSE at tau1 = 0.50, since
0.50188 + 0.58333 = 1.0852 > target 1.0832). So the certified 41/80 has a true margin of only about 0.01 in tau1.

## R2G-NUM (status numerical; reproducibility only) -- REPRODUCED (19:05 UTC)
Re-ran the attack's own scripts (read-only, my seeds): opt_relax.py 1 6 2 (seed 4, 12 starts): 0.5236 at eps = 0 (= relax_m1k2.log);
opt_relax.py 2 6 2 eps >= 0.1: 0.5166 at eps = 0.1438 (= relax_e_2_0.1.log); opt_relax_bc.py 2 6 2 eps >= 0.0015: 0.4918 at
eps = 0.11663 (= relaxbc_2_0.0015.log); opt_relax_bc.py 1 6 2 eps >= 0: seed 4 found only 0.4880 (local search), seed 7 gives 0.4920
at eps = 0 (= relaxbc_1_0.0.log). The attack's scripts are REAL-only; my complex version (ref_relax_bc_c.py, seed 7, 10 starts)
gives the same 0.4920 at eps = 0. Sum-form sanity hunt for the certificate itself (ref_hunt_sum.py: general complex contraction Q,
D_AB >= 0.5125, both compressions not negative definite): max D_AC + D_BC = 1.0582 (local) < certified 1.0957, consistent with the
attack's sum2 value 1.0508 at D_AB >= 0.52. Caveat on wording: these are local maxima (lower bounds for the true maxima); "the
relaxed problem is at most 0.527 for every eps" in the summary is numerical evidence, not a bound. Note also that for m = 2 the
eps-restricted value is NOT decreasing (0.5166 at eps = 0.1438 for eps >= 0.03 and >= 0.1, above m = 1's 0.5043), so the round-7
conjecture R56-MONO (decrease in eps) is not supported for m = 2 by these local values (not claimed here).

## RK2-56DEG-CLOSE -- conjecture (not refereed as a proof); the proved parts it cites are those verified above.

## Test realizations (19:08 UTC)
ref_rlz_rank.py on the 21 realizations of round3/verify-d20/rlz.py (base, blow-ups, complex, degenerate, splits): every 10-event
context has r = rank E|S_X equal to 1 or 9, none has r = 2, and none lies in an open partition (10,10,x). So all event-level claims
of r2gap are vacuous on them (as the round-7 referee found); the identities were tested on synthetic subspace models (ref_r2g.py,
ref_top.py) instead.

## R2G-TAILBC -- CORRECT (computer-assisted; certificate re-run and re-read) (19:10 UTC)
(r,r) at 41/80 re-run: "mode 3 (r,r) tau 41/80 target 10957/10000: PROVED (interval arithmetic), boxes 74931328, certified 36126844,
dropped 1342020, interval check failed and split 0, max mu 720.6, 1224.6s" (v_05125_rr.log) -- box counts identical to the attack's
bb_05125_rr.log (deterministic code). With the cheap types (re-run, identical counts), the exclusion of type -1, and the soundness
reading above, R2G-TAILBC holds for tau1 = 41/80 and, by monotonicity in tau1 (and the separate 103/200 re-run), for 103/200, 13/25,
21/40, 53/100. Exact up to the library assumption already accepted in rounds 6-7 (glibc cos/sin/sqrt error < 4e-16, widened by
4.5e-16 / 4e-16; outward rounding emulated by dn/up after every operation; no FMA contraction). Margin remark: the true optimum of
the asymmetric statement is about 0.502 in tau1 (hunt above), so 41/80 is close to the limit of what this statement can give.

## R2G-SMALL2 -- CORRECT (computer-assisted through R2G-TAILBC(41/80)) (19:10 UTC)
Chain re-derived: all cross-degrees <= 3 => Prop 3.90(a) (hypotheses checked in exclusions/13: 10-event base, open partition,
positive, degrees <= 3 both ways; (10,10,x), x <= 12, is open) for (A,B), (A,C) with base A and (B,C) with base B gives
D_AB, D_AC, D_BC > 7/12 (= trace norms of Y_B^A, Y_C^A, Y_C^B of R56-STR(d),(e)); R56-RED puts (L, B1, Pi_C) under the hypotheses
of R2G-TAILBC with numbers D*_AB, D*_AC, D_BC; R2G-AB gives D*_AB > 7/12 - sqrt((3/4)eps(m+3eps/4)) >= tau1 and R56-LOSS gives
D*_AC > 7/12 - (sqrt3/2)sqrt(m eps) >= tau1 (as (3/4)m eps <= (3/4)eps(m+3eps/4) <= a^2); contradiction. The hypothesis is monotone
in eps. Exact Fraction checks (ref_top.py) of all ten stated thresholds pass; for 41/80: exact roots 0.00665658 (m = 1) and
0.00334072 (m = 2), stated 104/15625 = 0.006656 and 167/50000 = 0.00334 lie below them (slack 4.4e-7, 1.1e-6 in the inequality).

## R2G-WINDOW -- CORRECT (computer-assisted) (19:10 UTC)
Lower end: R2G-SMALL2 with tau1 = 41/80 (verified). Upper end: R2G-TOP (verified, now also by exact rational arithmetic) with
D_BC > 7/12 from Prop 3.90(a) with base B (|B| = 10, so dim B1 = 2). So under all cross-degrees <= 3: 0.006656 < eps < 0.1479
(m = 1, n_t = 6) and 0.00334 < eps < 0.1479 (m = 2, n_t = 5). (For n_t = 6 with ranks (3,2) apply it with the rank-2 context as A.)

## RG-LIN addendum (19:12 UTC)
Per-model diagnostic (ref_r2g_diag.py, v_r2g_diag.log): the full-matrix error 1.4e-11 occurs in ONE model only (m = 2,
eps = 1.5e-6, where the second singular value of Gamma is ~1e-3 and the U_0/U_1 split is ill-conditioned); the other 23 models give
<= 3.3e-16, also with B_R recomputed directly as S_B cap R. Numerical conditioning, not a defect of the identity.

## Independent float test of the certified (r,r) statement (19:13 UTC)
ref_dualhunt.py: maximises g = min_{mu >= 0}[tr(W_A + W_B - mu Lam)_+ - mu/4] (= the SDP-dual value of max tr((W_A+W_B)Q) over
0 <= Q <= 1, tr(Lam Q) <= -1/4) over all principal angles with D_AB >= tau, sum k(1-k) >= 1/4 and ALL reflections W_A(t, phi),
W_B(t') (150 random starts + Nelder-Mead): tau = 0.5125: max g = 1.0744 < certified target 1.0957 (consistent, margin 0.021);
tau = 0.50: max g = 1.0926 > target 1.0832 (the (r,r) statement is false there; explains the attack's "cannot split").

## R2G-TOP -- verdict refined to FIXABLE GAP (wording of the "in particular" clause) (19:13 UTC)
The main implication (D_BC > 7/12 => eps < 0.1479) is correct in the stated generality (any realization, setting of R56-STR,
|B| = 10). But the clause "In particular this holds when all B-C degrees are <= 3, by Prop 3.90(a) with base B" inherits
"any realization" from R2G-TOP-INEQ, while Prop 3.90(a) needs a realization of an OPEN partition with ALL PROBABILITIES POSITIVE.
Fix: "In particular, in a positive realization of (10,10,x), x <= 12 (an open partition), this holds when all B-C degrees are <= 3
in both directions (Prop 3.90(a) with base B)." R2G-WINDOW and R2G-SMALL2 already carry these hypotheses, so nothing downstream
changes.

## All five certificates reproduced (19:17 UTC)
(r,r) re-runs at 53/100, 21/40, 13/25: PROVED with 4835390 / 7302430 / 12851006 boxes (certified 2293493 / 3503638 / 6152787,
dropped 127402 / 150777 / 275916, 0 failed), identical to bb_053_rr.log, bb_0525_rr.log, bb_052_rr.log; cheap types at these three
values identical to bb_other.log (v_other2.log). Together with 103/200 and 41/80 above: every certificate log of the attack reproduced.

## SUMMARY (19:17 UTC)
| claim           | status claimed    | verdict      | basis |
|-----------------|-------------------|--------------|-------|
| R2G-TAILBC      | computer-assisted | correct      | code byte-identical to the round-6 verified ref_bb_iv.cpp, re-read (tau only in the drop rule, target only in acceptance; W-variation bound re-derived); all 5 (r,r) and 15 cheap runs re-run with own compile, identical box counts, 0 failed checks; targets < tau1 + 7/12; type -1 excluded since tau1 > 1/2; monotone in tau1; float hunts 0.50188 (asym. max-min) and 1.0744 (dual, < 1.0957) |
| R2G-AB          | proved            | correct      | SVD block computation and Cauchy-Schwarz re-derived; independent rotated models |
| R2G-SMALL2      | computer-assisted | correct      | chain Prop 3.90(a) x3 + R56-RED + R2G-AB + R56-LOSS + R2G-TAILBC(41/80); all 10 thresholds exact-rational checked (below the roots 0.00665658 / 0.00334072) |
| R2G-TOP-INEQ    | proved            | correct      | Lam spectrum, N = JJ^*, von Neumann pairing re-derived; tight (constrained hunt max 8e-12 ~ 0), never violated |
| R2G-TOP         | computer-assisted | fixable-gap  | value 0.1479 re-proved in exact rational arithmetic (357 intervals, max 0.1478986955); the "in particular" clause must add "positive realization of an open partition" (hypotheses of Prop 3.90(a)) |
| R2G-WINDOW      | computer-assisted | correct      | R2G-SMALL2(41/80) + R2G-TOP with the correct hypotheses (stated in the claim) |
| RG-SYM          | proved            | correct      | re-derived; proof text contains a garbled fragment (presentation only) |
| RG-LIN          | proved            | correct      | re-derived (incl. factor 3/4 in ||Y_B||^2, equal dimensions m + 2); 1.4e-11 outlier traced to one ill-conditioned model |
| RG-RELAX        | proved            | correct      | isometry V_B, P_L b_k = (sqrt3/2)P_L phat_k; checked |
| RG-OMEGA        | proved            | correct      | chord + Cauchy-Schwarz; pigeonhole + interlacing; random tests |
| R2G-NUM         | numerical         | correct (reproduced, guidance only) | attack scripts re-run (0.5236, 0.5166, 0.4920, 0.4918) and a complex version (0.4920); local maxima, not bounds |
| RK2-56DEG-CLOSE | conjecture        | unverifiable | conjecture; numerics reproduced, nothing to prove |
No claim is wrong. No PRIOR- claims were submitted. Test realizations (rlz.py) contain no rank-2 ten-event context, so all
statements were tested on synthetic models. END (19:17 UTC).
