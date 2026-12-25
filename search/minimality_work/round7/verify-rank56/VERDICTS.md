# VERDICTS for direction rank56 (round 7)

Start: 2026-12-25 07:23:13 UTC. Deadline (50 min): 08:13:13 UTC.

Files read: CONTEXT2-7.md, exclusions/13 (Lemma 3.74, Prop 3.89, 3.90, 3.95, 3.96, Lemma 3.98, Thm 3.99), rank56/NOTES.md
(entries 1-11 + FINAL REPORT), round6/verify-rank2/ref_bb_iv.cpp (md5 bae9b37b..., identical copy compiled here).
Citation map (round-6 name -> repository number): RK2-HALF = Prop 3.89(a); RK2-DUAL = Prop 3.89(b); RK2-DEG+ = Prop 3.90(a);
RK2-56 = Prop 3.96(d)-(g) (kappa of round 6 = Upsilon of 3.96(e)); RK2-TAIL3 = Lemma 3.98(a); RK2-DEG3 = Thm 3.99(a).

My own checks: ref_str.py (independent builder: C psi + n_t trine planes + m tilted planes + R1, L a random 2-plane of
span(phat_k, k > n_t) + R1, triangle-free trace imposed in half of the models, then a RANDOM UNITARY; every object U, L, U_0,
U_1, R, N, R1, B1, C1, Gamma, J recomputed from (Pi_A, Pi_B, Pi_C, psi) only).  Log ref_str_3.log: 23 models, m = 1, 2,
dim C1 = 2, 3, 4, eps in [1e-5, 0.68]; rank E|S_A = 2 and n_t = 7 - m recovered in all; every identity of R56-STR (a)-(e),
R56-RED to <= 1.0e-14; LOSS/pinching/DUAL inequalities never violated (max of lhs - rhs: -2.6e-3, -9.6e-5, -2.6e-3, -0.278);
BLOCK on 20000 random complex cases: min(rhs - lhs) = 1.6e-7 >= 0.

## R56-STR -- CORRECT (07:29 UTC)
Re-derived (a)-(e) line by line. (a) psi, T_k reduce all three projectors, so R does; N_k reduces Pi_B, Pi_C (Prop 3.89(a));
N_k perp T_j since <p_j|p_k> = (3/4)<u_j|u_k> = 0 and p perp U; S_A = C psi + U_0 + U_1 + L with L perp psi, U and
L perp p_k (k <= n_t) because <l|p_k> = <l|Pi_A p_k> = 0; dimension count |X| - 1 - n_t - m = |X| - 8. (b) l in span(phat_k) + R1
gives Gamma*Gamma + J*J = 1; Pi_A phat_u in L (3.74(c) proof) gives eps = sum ||Pi_A phat_u||^2, basis independent (HS norm of
u -> Pi_A D u), = (16/3)||Upsilon||_HS^2 by Prop 3.96(e). (c) <b_k|l> = (sqrt3/2)<phat_k|l>, <c_k|l> = -(sqrt3/2)<phat_k|l>,
<b_k|c_k> = 1/4 - 3/4 = -1/2, B1 perp c_k, C1 perp b_k: <Pi_B l|Pi_C l> = (3/8)|Gamma l|^2 + <l|P_B1 P_C1|l>; Lemma 3.74(d)
(triangle-freeness) gives -1/8. (d) Pi_B u_j = u_j/4 + (sqrt3/4)phat_j etc.; 4X*X = (3/4)Gamma*Gamma. (e) on b_k (k > n_t)
Pi_B Pi_C b_k = |<b_k|c_k>|^2 b_k = b_k/4; R1 reduces Pi_C. Numerically confirmed on independent rotated models (above).
Notation only: "(16/3)||kappa||_HS^2" = (16/3)||Upsilon||_HS^2 of Prop 3.96(e).

## R56-RED -- CORRECT (07:29 UTC)
dim L = 9 - 7 = 2, dim B1 = |B| - 8 = 2 for |B| = 10; P_B1 Pi_C = P_B1 P_C1 (B1 in R, R reduces Pi_C, B1 perp c_k) gives
Re tr(P_L P_B1 Pi_C) = tr(P_L P_B1 P_C1) = -1/8 - 3eps/8 <= -1/8 and P_B1 Pi_C P_B1 = P_B1 P_C1 P_B1 (D_BC exact);
P_L Pi_C P_L - 1/4 = H_C on L. Checked (RED identity 4.2e-16, D_BC exact 4.7e-15).

## R56-LOSS -- CORRECT (07:29 UTC)
Triangle inequality with [[0,-X],[-X*,0]] (eigenvalues +-sigma_i(X)), pinching for the lower bound, tr 4X*X = (3/4)eps,
||Gamma||_1 <= sqrt(rank)||Gamma||_HS; rank Gamma = dim span{Pi_A phat_k : k > n_t} = 7 - n_t = m (kernel of u -> Pi_A p_u is
U_0). Only rank <= m is needed. Checked on all models.

## R56-BLOCK -- CORRECT (07:29 UTC)
Re-derived: Y = [[0,XP_s],[P_sX*,0]] + Y_b; Y_b = [[0,X_b],[X_b*,H_b]] (+) H_s since X_b P_s = 0; with Z_+ = [[Delta_+,X_+],
[X_+*,H_+]], Z_- = [[Delta_-,-X_-],[-X_-*,H_-]] (PSD, Schur complement 0) one checks entrywise that
(Z_+ + Delta_- (+) 0) - (Z_- + Delta_+ (+) 0) = [[0,X_b],[X_b*,H_b]]; trace norm <= sum of traces = tr H_+ + tr H_- +
2tr(Delta_+ + Delta_-), and tr(Delta_+ + Delta_-) = tr(X P_b |H|^{-1} P_b X*). The "(3/8)eps/eta" remark: 2||X||_HS^2/eta =
(3/8)eps/eta. Random test min slack 1.6e-7 >= 0.

## R56-DUAL -- CORRECT (07:29 UTC)
D_AC = tr(W Y_C^A) = tr(W_LL H_C) - 2Re tr(W_ML X*); column of a contraction: W_ML*W_ML <= 1 - W_LL^2, Douglas factorisation
W_ML = K(1-W_LL^2)^{1/2}, ||K|| <= 1, so |tr(W_ML X*)| <= ||X(1-W_LL^2)^{1/2}||_1; P_L P_C1 P_L = J*P_C1 J (C1 in R1);
tr(Lam_1 P_C1) = tr(JJ*P_B1P_C1) + conj(same) = 2tr(P_L P_B1 P_C1) = -1/4 - 3eps/4; tr(MQ) <= tr M_+ for 0 <= Q <= 1, mu >= 0.
Checked with true sign operators and mu in {0,0.3,1,3,10}: max(D_AC + D_BC - bound) = -0.278.

## R56-NT -- CORRECT (07:29 UTC)
"Common trine plane" is symmetric in the three contexts; Lemma 3.74(c) (applied to any 10-event context, it is stated for an
arbitrary 10-event context with Y, Z the other two) identifies n_t(X) with the largest number of pairwise orthogonal common trine
planes (maximality: orthogonal planes have orthogonal A-lines inside U_0). So n_t(A) = n_t(B) and 9 - 2r_X <= n_t <= 9 - r_X for
both; the rank ranges listed (n_t = 6: r in {2,3}; 5: {2,3,4}; <= 4: r >= 3; 7: {1,2}) follow by arithmetic.
  (07:33) Extra check for R56-NT (ref_nt.py + inline run): on 16 rotated synthetic models n_t computed from A's side (dim U_0(A))
  and from B's side (dim U_0(B), with p_w = (Pi_A - Pi_C)w) agree in all (6 for m = 1, 5 for m = 2; r_B = 3 resp. 4), and
  9 - 2r_B <= n_t <= 9 - r_B holds.  Test realizations (rlz.py: 21 realizations incl. splits, blow-ups, degenerate ones):
  every 10-event context has (r, n_t) = (1, 8) or (9, 0); none has r = 2, so R56-STR/RED/LOSS/SMALL are vacuous there and
  synthetic models are the only test bed (as the attack says).

## R56-TAIL3LE -- logic re-derived (07:34 UTC); certificate re-run pending
Read ref_bb_iv.cpp (99 lines) completely. The accepted-box statement is: Z >= 0, Z - M >= 0 (interval LDL*), M = W_A(c) + W_B(c)
- mu*Lam_low, and tr Z - mu/4 - (trW_A + trW_B)/4 + err <= target. Soundness for the relaxed hypotheses:
 * tr(MQ) <= tr M_+ <= tr Z needs only 0 <= Q <= 1 (tr(M_+Q) <= tr M_+, tr(M_-Q) >= 0; tr M_+ = tr(P_+MP_+) <= tr(P_+ZP_+) <= tr Z).
 * mu*tr(Lam Q) <= -mu/4 needs mu >= 0 and tr(Lam Q) = 2Re tr(P_A P_B Q) <= -1/4. Every mu is > 0: boxes start with mu = 1
   (line 84), children inherit bm, bm changes only by multiplication/division by 1.6 and its square roots (lines 90-92) or is
   set to 1e-3 (line 93). (mu can drift below 1e-4 over generations; irrelevant, only mu >= 0 matters.)
 * -mu*Lam <= -mu*Lam_low needs mu >= 0 and Q >= 0 (Lam is diagonal in the fixed basis (p8,m8,p9,m9) with entries k(1+k),
   -k(1-k); lamlo uses kl(1+kl) and -max k(1-k): I re-derived Lam = k((1+k)pp* - (1-k)mm*) per block).
 * centre-vs-true sign operators: tr(Delta Q) <= tr Delta_+ = ||Delta||_1/2 (tr Delta = 0, same type) for any 0 <= Q <= 1.
 * dropped boxes: dmax < tau (D_AB depends only on k8, k9), k8 > k9 (relabelling), qm8 + qm9 < 1/4: infeasible because
   tr(Lam Q) >= -tr(Lam_- Q) >= -sum k_j(1-k_j) for 0 <= Q <= 1. Phase/conjugation reductions: Q -> UQU*, Q -> conj(Q) keep
   0 <= Q <= 1. Type -1: D <= 1/2 for Q >= 0. Q only enters through PQP, P = projector onto A* + B* (dim <= 4; degenerate
   blocks k in {0,1} are inside the parameter domain).
 So the program proves the inequality/contraction version, exactly as the attack says. Also: the statement is monotone in tau,
 so the single run at tau = 0.535 implies the cases 7/12, 0.55, 0.54.
 Independent local hunt (ref_hunt_le.py: Q a general contraction on C^4, inequality constraint, SLSQP, 24 completed starts):
 best min(D_AB, D_AC, D_BC) = 0.526857 (constraint active), below 0.535; matches 0.5269 of the attack and of round 6.
 Re-run (same source, md5 identical, compiled g++ -O2 -ffp-contract=off): (p,p) 132 boxes, (r,p) 870, (p,r) 870: all PROVED at
 tau = 107/200, target 10699/10000 (v_0535_other.log). (r,r) running in background (v_0535_rr.log).

## R56-SMALL -- chain re-derived (07:36 UTC); depends only on R56-TAIL3LE at tau = 0.535
All cross-degrees <= 3 => Prop 3.90(a) (= RK2-DEG+; hypotheses: 10-event base in an open partition, positive, degrees <= 3
in both directions) for (A,B), (A,C) with base A and (B,C) with base B (|B| = 10): tr|Theta_AB|, tr|Theta_AC|, tr|Theta_BC| > 7/12,
and Theta_AB = Y_B^A, Theta_AC = Y_C^A, Theta_BC = Y_C^B are exactly the operators of R56-STR(d),(e). R56-LOSS:
D*_AB >= D_AB - 2||X||_1 - 3eps/4 > 7/12 - [(sqrt3/2)sqrt(m eps) + 3eps/4] >= 7/12 - 29/600 = 321/600 = 0.535, likewise
D*_AC > 0.535, D_BC > 7/12; R56-RED puts (L, B1, Pi_C) under R56-TAIL3LE(0.535): contradiction. Thresholds recomputed:
roots eps* = 0.0028457952 (m = 1, n_t = 6) and 0.0014863936 (m = 2, n_t = 5); the stated 0.0028457 and 0.0014863 lie below the
roots (lhs 0.0483325, 0.0483318 <= 0.0483333); 1/360 -> 0.0477269, 1/680 -> 0.0480698. Upper end: proof of Prop 3.96(g) gives
sigma_BC < 1/4 - (19/12 - 2sqrt(13/24)) = 0.1386268, eps <= (4/3)sigma_BC < 0.1848357 (< 0.18484 as stated; the repository
statement rounds this to 0.186). Fallback: even without the new run, tau = 0.54 (verified in round 6) gives the same theorem with
13/300 (eps <= 0.002307 / 0.001200).

## (not required) R3-NUM numerical witness reproduced (07:36 UTC)
../rank56/opt_r3.py 3 3 9 5 6 (seed 5, 6 starts): max-min 0.6607 with (D_AB, D_AC, D_BC) = (0.6607, 0.6607, 0.6607) and the
constraint tr(P_L P_B P_C) = -1/4 to 1e-7. As a witness this robustly shows the relaxed rank-3 tail problem exceeds 7/12 (margin
0.077 >> constraint error), so "DEG+ at 7/12 + trace-constrained tail lemma cannot exclude r = 3" is right as a statement about the
method (the relaxation ignores e.g. G_L > 0; that is consistent with its "numerical/guidance" label).

## R56-TAIL3LE -- CORRECT (computer-assisted certificate re-run and re-read) (07:41 UTC)
(r,r) re-run finished: "mode 3 (r,r) tau 107/200 target 10699/10000: PROVED (interval arithmetic), boxes 34702592, certified
16641084, dropped 713412, interval check failed and split 0, max mu 679.5, 730.6s" (v_0535_rr.log) -- box counts identical to the
attack's bb_0535_rr.log (deterministic). With (p,p), (r,p), (p,r) PROVED and type -1 trivial (D <= 1/2), and the soundness
reading above (only 0 <= Q <= 1, mu >= 0 and 2Re tr(P_A P_B Q) <= -1/4 are used), R56-TAIL3LE holds for tau = 0.535 and hence,
by monotonicity, for 0.54, 0.55, 7/12. Certificate exact up to the stated library assumption of ref_bb_iv.cpp (glibc cos/sin/sqrt
error < 4e-16; intervals widened outward after each operation), as accepted in round 6.

## R56-SMALL -- CORRECT (07:41 UTC)
Chain above re-derived; it now rests on the re-run certificate at tau = 0.535. Thresholds and the window end-points as stated are
right (0.0028457 / 0.0014863 are just below the exact roots; 0.18484 is the proof value of Prop 3.96(g)).

## (not required) R56-NUM spot checks with an independent complex hunt (07:43 UTC)
ref_hunt_tilt.py (R56-STR normal form, complex, eps fixed, tr(P_L Pi_B Pi_C) = -1/8, maximise min of the FULL numbers
tr|Y_B^A|, tr|Y_C^A|, tr|Y_C^B|; 4 SLSQP starts each): eps = 0.0028 (m = 1, k = 2): 0.5229; eps = 0.0015 (m = 2, k = 2): 0.5232;
eps = 0.01 (m = 1, k = 3): 0.5224; eps = 0.05 (m = 1, k = 2): 0.5109; eps = 0.15 (m = 2, k = 2): 0.5091. All optima have the three
numbers equal. Same values as the attack's opt_eps logs; no configuration above 7/12 found (supports R56-MONO, proves nothing).

## SUMMARY (07:44 UTC)
| claim        | status claimed     | verdict | basis of the verdict                                                                 |
|--------------|--------------------|---------|--------------------------------------------------------------------------------------|
| R56-TAIL3LE  | computer-assisted  | correct | ref_bb_iv.cpp re-read: only 0<=Q<=1, mu>0, 2Re tr(P_A P_B Q) <= -1/4 used; tau=0.535 re-run, all 4 types PROVED (r,r: 34702592 boxes, identical counts); monotone in tau; hunt 0.52686 |
| R56-STR      | proved             | correct | (a)-(e) re-derived; 23 independent randomly rotated models, objects recomputed from projectors, errors <= 1e-14 |
| R56-RED      | proved             | correct | dims 2/2, P_B1 Pi_C = P_B1 P_C1, constraint -1/8-3eps/8, D_BC exact                     |
| R56-LOSS     | proved             | correct | triangle inequality, pinching, tr 4X*X = 3eps/4, ||Gamma||_1 <= sqrt(m)||Gamma||_HS     |
| R56-BLOCK    | proved             | correct | PSD-difference decomposition re-derived; 20000 random cases, min slack 1.6e-7          |
| R56-SMALL    | computer-assisted  | correct | DEG+ (Prop 3.90(a)) x3 + LOSS + RED + TAIL3LE(0.535); thresholds recomputed (stated values just below the roots); upper end 0.18484 from proof of Prop 3.96(g) |
| R56-DUAL     | proved             | correct | Douglas factorisation + tr(MQ) <= tr M_+; tested with true sign operators, max(lhs-bound) = -0.278 |
| R56-NT       | proved             | correct | common trine planes symmetric; Lemma 3.74(c) for both 10-contexts; n_t(A) = n_t(B) on 16 models |
Notes (no effect on correctness): the round-6 names map to Prop 3.89(a) (RK2-HALF), Prop 3.90(a) (RK2-DEG+), Prop 3.96(d)-(g)
(RK2-56; "(16/3)||kappa||_HS^2" = (16/3)||Upsilon||_HS^2 of 3.96(e); its printed bound 0.186 is rounded, the proof gives 0.184836),
Lemma 3.98(a) (RK2-TAIL3), Thm 3.99(a) (RK2-DEG3). No test realization has a 10-event context of rank 2 (all have (r, n_t) =
(1, 8) or (9, 0)), so the event-level statements have no instance; the identities were tested on synthetic subspace models.
Numerical/conjecture claims (R56-NUM, R56-MONO, R3-NUM, RK2-56DEG) were not refereed as proofs; R3-NUM (0.6607) and R56-NUM
values were reproduced.  END (07:44 UTC).
