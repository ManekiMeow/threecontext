# VERDICTS: referee for h8close (round 8)

Start: 2026-12-25 18:26:37 UTC. Deadline: 19:26 UTC (60 min working time).

Sources read: CONTEXT8 (CONTEXT2-7 via the summaries there), exclusions/13 Prop 3.86, 3.101, 3.102 (and the (T2)/(R)
setting before 3.101), exclusions/01 Theorem 3.1, exclusions/03 Corollary 3.2, h8close/NOTES.md (entries 1-22, final
reports v1-v3).

## Verdicts (appended as reached)

- H8-PHI0: CORRECT. Column identity 3.86(d) with phi = 0 gives n = 3 + U, U in [0,1] (U <= sum_A u = 1), so
  (n,U) = (3,0) (three rigid nbrs) or (4,1) (six rigid events outside N_A(x)); Theorem 3.1 (01) forbids 3 rigid events
  in A when |Y| = 11. Re-derived.
- COLB: CORRECT. Re-derived chi conj(phi) b = sqrt(nu) chi Re(conj a b) + chi^2|b|^2 = u/4 - |a|^2/4 - (1/4 - chi^2)|b|^2
  from phi = sqrt(nu)a + chi b and u = |a|^2+|b|^2+4 sqrt(nu)chi Re(conj a b) (3.86(a)); chi <= 1/2: <= u/4 -
  (1/4-chi^2)|t|^2 and |t|^2 >= u/(1+2 sqrt(nu)chi) give theta u, theta = chi(sqrt(nu)/2+chi)/(1+2 sqrt(nu)chi);
  chi > 1/2: |b|^2 <= |t|^2 <= u/(1-2 sqrt(nu)chi). theta increasing in chi (num. derivative s/2+2chi+2s chi^2 > 0),
  = 1/4 at chi = 1/2. U <= 1 kills the |phi|^2 term. Also the t-monotonicity used in K2-CLOSE+: d theta/dt ∝
  chi(1/2 - 2chi^2) > 0 for chi < 1/2, so theta <= chi/2.
- K2-CLASSES: CORRECT. Common mass 1/12 = (T2) for two rigid events (= Thm 3.1 step 2); |N_X(a_i)| = 4, mass 1/3
  (3.102(e)); c < 1/9 on X (Cor 3.2) forces 1 + 3 events; X_0: 4 events, mass 5/12, each c > 5/12 - 3/9 = 1/12;
  u-sums 1/4, 3/4, 3/4, 1/4 (total 2). (c): (T2) with a rigid partner: <g_x|g_ai> = s_x, so sum c_x(3 + conj(r_a)f_x)
  = 1/4 (real); subtract both from the (R) first component (re-derived from s_a = sum_x s_x <g_x|g_a>), x0 counted twice
  if a ~ x0. (d) a_i isolated in D_X (3.102(a)); {x0} alone forces r_a conj f_x0 = 0, r_a != 0 (a non-rigid),
  f_x0 != 0 (H8-PHI0). (e) 0 = 1/2 + (3+w)/12, |f_x0|^2 <= 12 - 9 = 3, rho >= 27, u >= 3/4. (f) 3.101(a) counts.
- K2-DEG: CORRECT. Single-term real equation; |c_y r conj f_y| <= |r| sqrt(u_y(1-u_y))/3; g(u) = (1+2u)^2/(4u(1-u))
  decreasing on (0,1/4] (g' <= 0 iff 4u(1-u) <= 1-4u^2 iff u <= 1/4), g(1/4) = 3, u_y < 1/4 strictly (four positive u's
  summing to 1/4) -> rho > 3. a ~ x0: |r|(sqrt3/12 + sqrt3/12) >= 3/4 - (1-u)/3 > 5/12 -> rho > 25/12, u > 25/133.
- K2-DREQ: CORRECT. |r| >= |d - sigma - 3/2|/sqrt(d sigma - sigma^2) (Cauchy-Schwarz + sum u^2 >= sigma^2/d); minima
  1/sqrt7 (d=2, sigma -> 1/4), 5/sqrt11 (d=3, decreasing in sigma), 9/sqrt15 (d=4, sigma = 1/4); u-values 1/64,
  25/124, 3/8 recomputed exactly.
- K2-SUB: CORRECT. S = sum_{A_0} d_a(1-u_a) = sum_{X_0}(n_x - U_x) (N_A(x) in A_0); COLB + chord u/(1-u) <= 4u/3 on
  [0,1/4] give S <= 12 + 3 theta*; S >= 14 - D; single contributions <= 1/2 (d=0) and < 108/133 (d=1);
  2 - 3 theta* > 108/133 iff theta* < 158/399.
- K2-SUB+/K2-M4: CORRECT (with (iv) under theta* <= 1/4 as stated). (iii) n - U < 3 + 3theta* < 4; at x0 n-3-U <=
  3theta* < 1 so n_x0 <= 4, |N_0| <= 2. (i) via K2-X0COL: c**(3+W**) = 1/3 + 6c* > 1/6 (also the NOTES's original
  route, rho** > 10.8, is fine). (iv) sum_{n=4} U_x in [m_4 - 3theta*, H + m_4(1-H)]; m_4 = sum d_a - 12 >= 4 - p_1;
  m_4 >= 3 would need H <= 3/8 < 50/133 < H; p_1 = 5 gives > 3/4 + 50/133 > 1; p_1 = 2 gives m_4 = 2 and degrees 2.
- K2-X0COL: CORRECT. Re-derived c_y Re(r conj f_y) = (5 + W + 4u)/12, rho >= k(u); (1-2u)/(u(1-u)) is decreasing
  (numerator of derivative -1 + 2u - 2u^2 < 0) with value 8/3 at 1/4 while 8/(5+W+4u) < 8/3 for W > -2, so k
  decreasing, rho > (6+W)^2/3; max of 3(V-3)/(27+V^2) is 1/6 at V = 9. Corollary also holds when N_0 contains a
  d = 0 event (its term is -6c < 0), so "N_0 has an event with d >= 2 or |N_0| >= 3" is right as stated.
- K2-TWIN-P1: CORRECT. (a) single-term complex identity c_y(3 + r conj f_y) = 1/2 gives r_h conj f_y = K(u_y) =
  3(1+2u)/(2(1-u)); r_h = K f_y/|f_y|^2 depends only on y; c_h(3+K) = (1-u_h)/(2(1-u_y)). (b) COLB at y*: U_y* >=
  1 - 3theta* > 1/2 vs U_y* < (1/2 - Lambda) + Lambda. (c) 3v = 1 - Lambda < 1 so 3(1-v)/(2(1-u*)) > 1, W_b < -3,
  |r_b|^2 > 9/rho_y* > 3, u_b > 1/4 > Lambda >= u_b.
- K2-P2: CORRECT (computer-assisted, exact). Re-derived (alpha) U' <= 1 - U_y* <= 9theta* u*/(1-u*), (beta) rho_h'' >=
  K^2/rho_y'' = g(u_y''), u_low formula (root of 4(1+rho)u^2 - 4(rho-1)u + 1 = 0), u_y'' < 1/4 - u*, Psi increasing in
  U' and theta*. Reran cert_p2b.py: 0.1459/64 OK (gap 0.0637), 1/6/256 OK (gap 0.0265), 0.17 OK, 3/16 FAILS - as
  reported. Referee's own exact implementation ref_p2.py (no bisection: Psi(hi) <= lo <=> g(q) >= rho(hi) with
  q = 1/4 - w/(1+w), w = lo/(9theta)) confirms 0 failing subintervals at 1/6 (N = 64, 256, 1024) and 0.1459 (N = 64).
  Hand-chain values are valid upper bounds (e.g. Psi(0.41675) = 0.37648 < 0.37661, Psi(0.28485) = 0.21627 < 0.21666;
  at 0.1459: 0.36482, 0.29509, 0.21052). Critical theta* of the method ~ 0.18038 (float).
- K2-R: CORRECT. u_a' < 1/4 => rho_a' < 3 < 16/3, so W' <= -2 by K2-X0COL(ii), |f_x0|^2 > 4/3; COLB first form at x0
  (c = 1/12, u = 1/4, n = 4, |phi|^2 = |f|^2/12): (1-U)(1+|f|^2) <= 3theta* < 1/2 => U_x0 > 11/14; plus u_h > 1/4: > 1.
- K2-CLOSE+: CORRECT (computer-assisted only through K2-P2, whose certificate is exact and was reproduced
  independently). Case analysis re-checked step by step: |N_0| in {1,2} (|N_0| = 0 impossible by K2-X0COL(i));
  p_1 in {2,3,4}; p_1 = 4 and p_1 = 3 with |N_0| = 2 die by the u-budget (COLB at x0 gives U_x0 >= 1 - 3theta* > 1/2
  on N_0, disjoint from the heavy events); p_1 = 3, |N_0| = 1 gives H > 3/4, m_4 = 1, configuration (P) = (P1) or (P2)
  by K2-TWIN-P1(b); p_1 = 2 gives (R). chi-condition: theta_X <= chi/2 for chi < 1/2 (t-derivative ∝ chi(1/2 - 2chi^2)),
  so chi_X < 1/3 => theta*_X < 1/6; chi = 0.29 => theta <= 0.145.
- COL-CS: CORRECT, but NOT NEW: R_x conj f_x = (3 - n + U)/3 is exactly the first formula of Prop. 3.86(e) (3 sigma s_y =
  e^{i theta}Psi_y, c(n-3-U) = -Phi Psi, so R conj f = Psi Phi/(3c)), and the inequality is 3.86(e)'s bound
  Psi^2 <= c(n-U)U combined with |phi|^2 <= u (3.101(a)). n = 3 form U <= 27u/(1+8u) re-derived.
- H8-DEG2: CORRECT. Re-derived (R): 3m + r_a F = 1 and 3 conj(F) + r_a Q = nu r_a, so F = (nu - Q)conj(r_a)/3,
  m = (3 - kappa)/9; C-S |F|^2 <= mQ gives 3Q >= nu kappa; |N| = 2: U = kappa - 1 >= Q gives kappa >= 3/(3-nu);
  Q = nu - kappa/rho gives kappa <= 3 nu rho/(nu rho + 3); hence nu rho(2 - nu) >= 3 (a rigid a has |N| = 4, so rho > 0).
- YZ-CALC: CORRECT. All identities re-derived by hand from the decomposition C psi + trine planes + R:
  (YZM) <e_Y|(1+2Pi_A)|e_Z> = -1/2 + 2(1/4) = 0 on each trine plane, 3ss' from psi, t^*Gam t' from R, G o K = 0 by
  triangle-freeness; (YZR) from expanding psi and z_k in S_Z; (YZDEG) eliminating p = sum s_z t'_z; (YZT2) from
  <trine_y|trine_y'> = -ss' - t^*t'; (YZSIGN) (1-2Pi_A)e_Y = -e_Z; (YZ3P) <Pi_Z e_Y|Pi_A e_Y> = -1/8 and G o K = 0;
  (YZSA) = (MM^* - NN^*)/2 off the diagonal, since on common nbrs and on non-nbrs the M and N products agree and on the
  symmetric difference they are opposite; MM^* has no trine part ((1+2Pi_A)e_Y = 2e_Y + e_Z is orthogonal to e_Z...
  i.e. Pi_Z kills it). The |Y| = 11 form: Gam Gam^* - Gam'Gam'^* = 4(C L_Z L_Y^* + h.c.) = 2 sqrt(nu)chi(e1e2^T + e2e1^T),
  so I + that = G_Y. Rerun check_yz.py seed 17 (new seed): all identities <= 4.4e-15 (log rerun_check_yz_s17.log).
- TAIL-COVER: CORRECT. (i) ||H - I/4|| <= 3/4 since 0 <= CC^* <= I; (ii) ||I/4 + beta e2e1^T|| =
  (beta + sqrt(beta^2 + 1/4))/2 <= 1/4 + beta, beta = sqrt(nu)chi <= omega/2 <= 1/2; A-side version is (YZ3P-A) with
  empty left side (adjoint operator, same norm); (iii) 3.86(f) and spec(ll^* + P_YR + P_ZR) in [0,3]. Rerun margins
  (seed 17): 0.167, 0.472, 0.472.
- K2-RED: CORRECT (reformulation). Re-derived |alpha_a|^2 = 8c_a, the edge/non-edge overlaps from the edge formula,
  <alpha_1|alpha_2> = -1/9, <alpha_i|beta_y> = -(4/3)s_y / (2/3)s_y, the ONB e+-, the projections and norms 32c/7,
  16c/7, 8c/7, the trace 2, P_Omega alpha_a = -(2/sqrt14)s_a e+ (<alpha_1|alpha_a> = -s_a/3), |alpha^perp|^2 = 54c/7,
  the Parseval property (alpha_i in Omega) and the shifts k_cls = 8/7, 2/7, -4/7.

### Reproducibility and own numerical tests (18:35 UTC)
- cert_p2.py / cert_p2b.py: reproduced exactly (see K2-P2). Own exact implementation ref_p2.py agrees.
- check_x0col.py: reproduced (max c(3+W) = 0.166495 < 1/6; max 3(V-3)/(27+V^2) -> 1/6 at V = 9; 0 violations).
- check_cs.py: the logged numbers (40 pairs, 604 events, 4.99e-15 / 1.38e-12 / slack 2.08) are reproduced by
  `check_cs.py 5 20` (the log omits the second argument 20; with the default T = 30 one gets 58 pairs, 875 events,
  identical maxima). Minor reproducibility note only.
- check_colb.py: reproduced exactly (G formula 2.05e-14, top eigenvalue -4.73e-6 over 441 cases).
- check_yz.py: new seed 17 reproduces all identities at <= 4.4e-15 and the TAIL-COVER margins.
- ref_rlz.py (referee's own code) on the rlz.py test realizations, 15 of 45 realizations (including point/line splits
  and 8 degenerate ones built with rlz.degenerate) have a rank-one 10-context with eight planes, 30 (A,X) cases:
  3.101(a) 1.7e-15, |phi|^2 <= u, COL-CS identity 1.7e-15 and inequality (equality cases at 6.6e-14), column identity
  3.3e-15, (R) both components 3.9e-15, H8-DEG2 m = (3-kappa)/9 9.9e-15 and nu kappa <= 3Q (1e-13), (T2R) 1.3e-15,
  rigid-pair common mass 1/12 4e-16. Log ref_rlz.log.
- ref_colb.py: 2e5 random (nu, chi, A, B): COLB identity 2.8e-14, inequality never violated in either regime.
  REMARK (improvement, not an error): theta* is not sharp. The sharp constant is the top root theta_ex of
  lam^2(1 - 4nu chi^2) - lam chi^2(1 - 2nu) - nu chi^2/4 = 0 (top generalized eigenvalue of
  [[0, s chi/2],[s chi/2, chi^2]] against G_X), e.g. theta_ex = 0.1071 vs theta* = 0.1269 at (s,chi) = (0.5,0.3).
  Since every step of K2-CLOSE+ uses only "chi conj(phi) b <= theta u", K2-CLOSE+ holds with theta_ex in place of
  theta*; sup_{s <= sqrt(1-chi^2)} theta_ex < 1/6 for chi <= 0.37 (ref_theta_exact.py), versus chi < 1/3 claimed.
- ref_yz.py (referee's own implementation, independent of check_yz.py) on the 15 rlz.py rank-one eight-plane cases
  (incl. split/degenerate): YZM 1.7e-15, G o K 2e-16, YZSIGN 2.7e-15, YZR 7e-16, YZDEG 1.4e-15, YZT2 7e-16,
  YZSA 1.2e-15, YZ3P 1.2e-15; TAIL-COVER margins 0.167 (i), 0.488 (ii). Log ref_yz.log. Confirms YZ-CALC/TAIL-COVER.
- Note on COLB wording: for chi > 1/2 the formula needs 2 sqrt(nu)chi < 1 (stated in NOTES entry 11, omitted in the JSON
  statement); at nu = chi^2 = 1/2 G_X is singular and theta* = +infinity (vacuous). Harmless.
- ref_x0col.py: direct adversarial search for K2-X0COL(ii) that does NOT use the derived inequality (unknowns r, f_x0
  complex with |f_x0|^2 <= 3, u_y in (0,1/4); the X_0 equation fixes r conj f_y; feasibility |f_y|^2 <= rho_y):
  3e5 random feasible points give max c_a(3+W) = 0.1605; Nelder-Mead refinement converges to the boundary u_y -> 1/4,
  |r| -> sqrt27, |f_x0| -> 1/sqrt3, W -> 3 (V = 9) with value -> 1/6 from below. So the bound is sharp and strict,
  exactly as proved.
- ref_cases.py: independent brute force of the combinatorial skeleton of K2-CLOSE+. All 8-event type multisets
  (d_a in {1..4}, adjacency to x0), with the linear constraints of the proven lemmas (K2-DEG lower bounds, |N_0| in
  {1,2}, a d >= 2 event in N_0, COLB at x0 when |N_0| = 2, D >= 2 - 3theta, m_4 = sum d - 12 in [0,4],
  H(m_4 - 1) <= 3theta), LP feasibility (HiGHS, strict inequalities with margin 1e-6): at theta = 1/6 - 1e-6 exactly
  two patterns survive, (P) [three (1,off), a0 = (2,on), four (2,off), m_4 = 1] and (R) [(1,off), a' = (1,on),
  a0 = (2,on), five (2,off), m_4 = 2]; at theta = 0.1459 only (P). This matches the reduction in the proof. (With margin
  1e-9 the solver tolerance admits boundary patterns such as four heavy events summing to exactly 1; those are
  excluded by the strict inequalities, so this is a tolerance artefact, not a gap.)

## SUMMARY TABLE (written 18:40 UTC, before the 19:26 deadline; all claims of the JSON result checked)
| claim | status (attack) | verdict | notes |
|---|---|---|---|
| K2-CLOSE+ | computer-assisted | correct | case analysis re-derived and brute-forced (ref_cases.py: only (P), (R) survive); chi < 1/3 => theta* < 1/6 |
| K2-X0COL | proved | correct | sharp: sup c(3+W) = 1/6 approached as u_y -> 1/4 (ref_x0col.py) |
| K2-TWIN-P1 | proved | correct | |
| K2-P2 | computer-assisted | correct | exact rationals reproduced; own exact check ref_p2.py (no bisection); method limit theta* ~ 0.1804 |
| K2-R | proved | correct | |
| COL-CS | proved | correct | not new: equivalent to Prop 3.86(e) + 3.101(a) |
| COLB | proved | correct | theta* not sharp; sharp theta_ex would extend K2-CLOSE+ to chi <~ 0.37; chi > 1/2 formula needs 2 sqrt(nu)chi < 1 |
| K2-CLASSES | proved | correct | |
| K2-DEG | proved | correct | |
| K2-DREQ | proved | correct | |
| K2-SUB | proved | correct | |
| K2-SUB+/K2-M4 | proved | correct | |
| H8-PHI0 | proved | correct | |
| H8-DEG2 | proved | correct | |
| YZ-CALC | proved | correct | re-derived; own code on rlz.py incl. split/degenerate (ref_yz.py) |
| TAIL-COVER | proved | correct | |
| K2-RED | proved | correct | reformulation; all constants re-derived |
No PRIOR- claims in the result. Numerical claims reproduced (one omission: check_cs.log was produced with T = 20).
Files: ref_p2.py, ref_rlz.py(+.log), ref_yz.py(+.log), ref_colb.py, ref_theta_exact.py, ref_x0col.py, ref_cases.py,
rerun_check_yz_s17.log, rerun_check_cs_s5.log, rerun_check_colb.log, rerun_check_x0col.log.
