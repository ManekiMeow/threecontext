# VERDICTS: referee of direction seven3 (round 7)

Start: 2026-12-25 07:09 UTC. Deadline: 07:59 UTC (50 minutes).

Inputs read: CONTEXT2-7, seven3/NOTES.md (final report 07:10), exclusions/13 (3.62, 3.74, 3.75, 3.89, 3.90, 3.95-3.99),
exclusions/01 Lemma 1.1, exclusions/03 Cor 3.2. Cited inputs exist and say what is used:
Lemma 1.1 (c <= 1/9), Cor 3.2 (no rigid event in (10,10,x)), Cor 3.62 (S_A cap S_Y = C psi, nine blocks),
Prop 3.89(b) = RK2-DUAL, Prop 3.95(b) = RK2-ID(b), Prop 3.75(a),(b), Lemma 3.98(a) (0.54, interval arithmetic),
(b) (theta_AB >= 3/4 => others <= 0.58), (c) (sum <= 1.86), Thm 3.99(c). The attack's four scripts were re-run
(07:12): outputs identical to the logs (check_cd 120/86 pairs, slack 8.5e-15 / 1.3e-14; check_korth 3.9e-15 / 6.1e-15;
check_zb 1592 triples, min slack 0.1006; check_dd 322 pairs).

## Verdicts (appended as reached)

### SEV3-CD: CORRECT (07:13)
Re-derived: on a D_X-edge <g_a|Pi_X|g_b> = sum over common X-neighbours = 0, so Y_ab = -(3/4)s_a s_b (a != b, so the
delta term is absent); tr(VY) = -(3/4)s^T V s; psi = sum_a s_a g_a and Y psi = psi - psi/4 - (3/4)psi = 0 give Ys = 0
(and s^T Y = 0, Y Hermitian), |s| = 1 so P_s is a projector and Y = P_s Y P_s; trace duality |tr(MY)| <= ||M|| tr|Y|.
Note: the hypothesis P_s V P_s != 0 is automatic when s^T V s != 0 (the same identity gives (3/4)|s^T V s| =
|tr(P_s V P_s Y)|). The remark "for sparse D no better than DUAL" is informal (CD >= the DUAL value of the same V since
||P_s V P_s|| <= ||V||); not load-bearing. Re-run plus own check below.

### SEV3-CDRATIO: CORRECT (07:13)
s s^T = diag(c) + V + C_cov (every off-diagonal pair is a D-edge or covered); P_s s s^T P_s = 0 gives
P_s V P_s = -P_s M P_s, M = diag(c) + C_cov >= 0 entrywise, (Ms)_a = s_a(c_a + c(Cov(a))); Schur test with s > 0
(positivity is used here) gives ||M|| <= max_a(c_a + c(Cov(a))); s^T V s = sum over ordered D-edges c_a c_b.

### SEV3-COV: CORRECT (07:14)
(d): seven planes + psi reduce all three projectors, Y^W_X = 0 on psi and on the seven W-lines (cosine 1/2), = H on
W_R, so tr|Y^W_X| = theta(W_R, X_R) = D_WX < 3/2 (each tail cosine < 1 by Cor 3.62). Cor 3.2: c_a < 1/9, so
sum c^2 <= max c < 1/9; numerator = 1 - sum c^2 - sum_a c_a c(Cov(a)) > 8/9 - kappa; denominator < 1/9 + kappa. (a) all
|Cov| <= 2 => kappa < 2/9 => D > 3/2, contradiction. (b) kappa < 1/3 => D > 15/16 >= 3/4 => Lemma 3.98(b) (only for the
pair (A,B), whose two tails are 2-dimensional; the statement restricts to it correctly). (c) Lemma 3.98(c):
2 * 15/16 = 1.875 > 1.86. Bases: the statement uses only A or B as bases (for x = 10, C could also serve; not claimed).

Own independent checks: ref_checks.py / ref_checks.log (07:16). Part 1 (21 rlz.py realizations incl. splits and
degenerate splits, 120 ordered pairs, 86 with D-edges): Ys = 0 to 1.3e-15, D-edge entries to 1.6e-15; CD with 40 V per
pair (signed real symmetric and complex Hermitian, not only V >= 0) min slack 6.6e-15; CD-RATIO min slack 9.3e-15; the
general COV chain tr|Y| >= (3/4)(1 - cmax - kappa)/(cmax + kappa) min slack 3.7e-15; CD equality in 26 ordered pairs,
including H33 itself (W = 12-context: X = 9-context 0.75 = tr|Y|, X = 12-context 2.25 = tr|Y|); ZB on 1523 triples
(W with all c > 0) identity 6.9e-15, V*V 4.3e-15, min slack 0.1006; DD 644 ordered pairs 1.9e-15.
Part 2 (60 synthetic seven-plane subspace models, real and complex, dim C_R = 2, 3, 4, random orthonormal event bases
with positive psi-overlaps): R reduces E (0), E = 0 on psi + planes (2e-16), E g_a = E zeta_a (3e-16),
3 s_a s_x + 2<E g_a|g_x> = s_a rho_a^* phi_x (1e-15), <g_a|Pi_X|g_b> = delta/4 + s_a s_b rho_a^* H' rho_b (8e-16),
tr|Y^W_X| = theta(W_R, X_R) (1.9e-15). Part 3: exact-trine pair models (OO* = I/4 + (3/4)ss^T both ways, O s_X = s_W,
U = 2O - s_W s_X^T unitary, 1.8e-15); PRIV(iv) quadratic-form formula on 200 random instances (5.6e-16);
PRIV(ii) last step: (sqrt3/2)s - 1/4 - (3/4)s^2 = -(3/4)(s - 1/sqrt3)^2 < 0 on [0, 1/3].

### SEV3-KORTH: CORRECT (07:17)
Re-derived. Edge formula (any realization): <g_a|E|g_x> = (1/2)<g_a|g_x> - (3/2)s_a s_x + <g_a|Pi_Z|g_x>, and the last
term vanishes on an edge by triangle-freeness. Seven common trine planes + psi reduce Pi_A, Pi_B, Pi_C, P, hence E;
E = 0 on psi and the planes (Lemma 3.74(a)), so E g_a = E zeta_a in R and <E g_a|g_x> = <zeta_a|P_{W_R} E g_x>; hence
O_ax = s_a rho_a^* phi_x on edges. Gram form: Pi_W Pi_X Pi_W = P + P_U/4 + P_{W_R} Pi_X P_{W_R} (the planes and R reduce
Pi_X, cosine 1/2 on each plane), P_U = Pi_W - P - P_{W_R}, which gives delta/4 + (3/4)s_a s_b + zeta_a^* H zeta_b. It
needs only the seven common planes (no use of r; for W = B or a 10-event C each plane meets S_W in a line, so
dim W_R = 2). (3): the K_x-Gram matrix of the points is diagonal and has rank <= rank K_x <= 3; the diagonal identity
gives rho_i^* K_x rho_i = (1/c_i)(1/4 - sum_{x' in N_X(i) - x}|O_ix'|^2).

### SEV3-PRIV: CORRECT (07:17)
Re-derived (i)-(iv). Nine cosines 1/2 and dim W' = dim X' = 9 give Y^W_X = Y^X_W = 0 (psi decouples since Pi_X psi = psi).
(ii): v_i conj v_j = 3/4 on N, |N| >= 3 => |v_j|^2 = 3/4 and equal phases; mass sum_N c_i v_i = s_x > 0 => e^{it} = 1,
c(N) = 2s_x/sqrt3; column norm (3/4)c(N) = 1/4 + (3/4)c_x <=> (sqrt3 s_x - 1)^2 = 0 => c_x = 1/3 > 1/9 (Lemma 1.1).
(iii): if every pair had exactly one common X-neighbour, (ii) forces |N_W(x)| <= 2, covering <= 10 < 45 pairs.
(iv): G_N^{-1} = 4(I - 3 s_N s_N^T/(1 + 3c(N))), w^* G_N^{-1} w = 4|w|^2 - 12 c_x/(1 + 3c(N)) = 1 - 9c_x(1 - c(N))/(1 + 3c(N))
< 1 for N != W (c > 0), so G_N - ww^* > 0, a sum of rank-one terms over x' != x. No realization has such a pair, so
the event-level statements have no instance; the algebra was checked on models (Part 3).

### SEV3-ZB: CORRECT (07:17)
O s_X = s_W and s_W^T O = s_X^T (psi in S_X and in S_W), so V^*V = 4O^*O - 4 s_X s_X^T = I - s_X s_X^T + 4Y^X_W;
O[P,Q] = 0 (triangle-freeness through z), (Vy)_P = -2|s_Q| s_P, |Vy|^2 = 1 - c(Q) + 4y^*Y^X_W y (s_X^T y = |s_Q|).
Seven planes, |X| = 10: Y^X_W is H on X_R and 0 on psi + lines, so y^*Yy <= max(h_1, h_2, 0). Exact-trine: Y = 0 both
ways (if P or Q is empty the inequality is trivial).

### SEV3-DD: CORRECT (07:17)
<g_a|F|g_b> = 0 + 0 + 0 for a != b without common neighbours in both other contexts, so <g_a|E|g_b> = -(3/2)s_a s_b;
||Pi_A E Pi_A||_F^2 = sum_a ||Pi_A E g_a||^2 <= sum_a ||E g_a||^2 = (|A| - 9)/4 (Lemma 1.1). Trivial, as stated.

### SEV3-REMAIN: CORRECT (07:18)
Lemma 3.98(a) at 0.54 (interval arithmetic) gives a pair with D < 0.54; every pair contains A or B as a 10-event base.
(2) Prop 3.89(b): def > 1 - (4/3)0.54 = 0.28 (both directions when |X| = 10: same nonzero eigenvalues). (3) CD bound
<= tr|Y| = D. (4) (3/4)(8/9 - 0.4702)/(1/9 + 0.4702) = 0.540187 > 0.54 (exact threshold 0.606667/1.29 = 0.470284);
c_b < 1/9 and 0.4702 > 4/9 give |Cov(a)| >= 5. (5) is SEV3-COV(a), (c). Items (2) and the "at least five" part of (4)
overlap with Theorem 3.99(c) (already in exclusions/13); the new content is kappa_X(W) > 0.4702 and (5).

### SEV3-H0 (numerical): CORRECT as numerical evidence (07:19)
h0_point.py re-run: identical output (residual 1.5e-11; (A,C) = (B,C) = (0.598911, 0.026089), D = 0.5728).
Independent re-find (ref_h0.py, own QR parametrisation, own seeds, 25 SLSQP starts): the same optimum 0.572822;
after Newton polishing of the two real constraint equations the residual |tr(P_A P_B P_C) + 1/8| is 5.7e-17 with the
same cosines (A,B) = (1/4, 1/4) exactly, (A,C) = (B,C) = (0.598911, 0.026089); sum 1.1456 <= 1.86, min 0 < 0.54, theta_AB
< 3/4 so TAIL2 is vacuous. (Any such tail has tr(P_{A_R}E^2) = 2(1/4) + 2 Re tr(P_A P_B P_C) = 1/4, i.e.
4 tr(Pi_A E^2) = 1 = tr Omega, so this consistency condition is automatic.) The consequence "D-edge bounds plus tail numbers cannot close seven planes" is a
correct reading of this evidence (a meta-statement, not a theorem: it concerns arguments of that specific form).

Remarks attached to the CORRECT verdicts above (none changes a statement):
* SEV3-COV(d) as written ("D_WX > ..., content for kappa < 8/9") is proved only for kappa < 8/9. For kappa > 8/9 it is
  trivial (right side < 0 <= D). At kappa = 8/9 exactly it reads D_WX > 0, which needs one more line: D_WX = 0 means
  H = 0, so <g_a|Pi_X|g_b> = (3/4)s_a s_b != 0 for all a != b, every pair is covered, Cov(a) = W - a and
  kappa = 1 - min c > 8/9 (Cor 3.2). So the statement is true as written; all uses ((a), (b), REMAIN(4)) have kappa < 8/9.
* SEV3-KORTH cites "Prop 3.75(b), RK2-ID(e)" for the edge formula; in exclusions/13 numbering this is step 1 of the
  proof of Lemma 3.54 (RK2-ID(e) of round6/rank2/NOTES.md, not Prop 3.95(e)). The Gram form is cited from results
  stated for the rank-one/rank-two context A; for W = B (or a 10-event C) the direct argument (common planes reduce
  all projectors, cosine 1/2 on each plane) is what applies, and it is in the proof. Citation-level only.
* SEV3-CD remark "D = K_10 gives (3/4)*9" holds for c = 1/10 uniform (in general (3/4)(1 - sum c^2)/||P_s diag(c) P_s||);
  "for sparse D no better than DUAL" is informal. Not load-bearing.

### SEV3-PRANGE (numerical): CORRECT as numerical evidence (07:21)
opt_p.py re-run: identical numbers ([-0.1298, 0.5567] for D_AB <= 0.02; [-0.1899, 1.2071] for D_AB <= 0.54, both dims).
The tail reduction of P_XY is right (E = P_R E P_R, so both traces live on R). The sentence on admissible covering
patterns (six 4's, four 3's) is a plausibility count without an explicit certificate (e.g. c_x = 1/10 needs
U_x >= 0.196 on the six 4-columns, which the row data allow): guidance only.

### SEV3-MT (numerical): CORRECT as numerical evidence (07:21)
opt_mt.py re-run: identical values (k = 2: 0.6161, 0.6614, 0.6666, 0.6666; k = 3: 0.6161, 0.7500, 0.7500, ...; the
t = 0 runs find no feasible point, value -1, which is why H0 is constructed by hand). Lower bounds for m(t) only.
Consistent with Lemma 3.98(a),(b) (theta_AB <= t < 7/12 there) and RK2-NUM. Own spot check: ref_mt.py (below).

### SEV3-CLOSE (conjecture): not a claim of proof; UNVERIFIABLE (open), as the attack itself states.
MT own spot checks (07:24): ref_mt.py reproduces m(0.25) >= 0.7500 for dim C_R = 3 (point (theta_AB, theta_AC,
theta_BC) = (0.25, 0.75, 0.75), residual 9e-10; this is the 7/4-sum point of RK2-NUM); ref_mt2.py reproduces
m(0.10) >= 0.6161 for dim C_R = 2 (9 of 10 warm starts, residual ~1e-7, SLSQP tolerance level; with a 1e-8 feasibility
cut no run qualifies, so this value is accurate only to the optimiser's tolerance). Guidance only, as labelled.

## SUMMARY (07:24 UTC; finished before the 07:59 deadline)

| claim | status claimed | verdict | note |
|---|---|---|---|
| SEV3-CD | proved | correct | re-derived; own checks with signed/complex V, equality on H33 (0.75, 2.25) |
| SEV3-CDRATIO | proved | correct | Schur test with s > 0; min slack 9.3e-15 |
| SEV3-COV | proved | correct | (a)-(d) re-derived from CDRATIO, Cor 3.2, Cor 3.62, Lemma 3.98(b),(c); boundary kappa = 8/9 of (d) needs one extra line (given), not used |
| SEV3-KORTH | proved | correct | re-derived; seven-plane steps checked on 60 synthetic models, general form on realizations; citation of the edge formula = step 1 of Lemma 3.54 |
| SEV3-PRIV | proved | correct | (i)-(iv) re-derived; algebra checked on exact-trine models; no event-level instance exists |
| SEV3-ZB | proved | correct | re-derived; 1523 triples, min slack 0.1006 |
| SEV3-DD | proved | correct | trivial, as stated |
| SEV3-REMAIN | proved | correct | from Lemma 3.98(a) at 0.54 (interval arithmetic), Prop 3.89(b), COV; (2) and ">= 5" overlap Thm 3.99(c) |
| SEV3-H0 | numerical | correct (numerical) | reproduced independently; constraint polished to 6e-17 with the same cosines |
| SEV3-PRANGE | numerical | correct (numerical) | re-run identical; covering-pattern sentence is a plausibility count |
| SEV3-MT | numerical | correct (numerical) | re-run identical; two values reproduced with own code |
| SEV3-CLOSE | conjecture | unverifiable | open, not claimed |

No PRIOR- claims (all inputs are verified results already in exclusions/13: Lemma 1.1, Cor 3.2, Cor 3.62, Lemma 3.54
step 1, Lemma 3.74, Prop 3.75, 3.89, 3.95, Lemma 3.98, Thm 3.99). Files: VERDICTS.md, ref_checks.py/.log, ref_h0.py/.log,
ref_mt.py/.log, ref_mt2.py/.log in search/minimality_work/round7/verify-seven3/.
