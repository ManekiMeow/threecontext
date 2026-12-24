# Referee verdicts on "stability" claims (round 2)

Started 2026-12-23. Claims: THM-S18, K2, COR-OPEN, DELTA-STAR, GF, T1-RIGID, BNB-XCHECK.
Verdicts appended below as they are reached.

## Progress log
* Ran agent scripts s18check{,2,3}.py, final_check.py, general_frame.py, enum_phi.py: outputs as claimed.
* indep_s18.py (referee's own code, no use of agent lib): on both blow-ups (only S18 instances, t = 1, 8 rigid) all of
  L1-L5 identities hold to <= 4e-14: kappa = 1/2, reduction by C psi, T, R; E = 0 on C psi + T; ||P_R g||^2 = u for all
  33+2 events; E g_a = alpha_a(r - q/2); edge formulas; frame diag(9,1); both nbhd equations; rank-one Lambda_N - D;
  Pi_A Pi_Z Pi_A = P + P_U/4 + t qq*; <a|Pi_Z|b> = y_a* G_t y_b/4; Thales sphere, sum d = 2 zhat, sum_pairs d.d = 0;
  m_Y(a) = 1/3 + 4 nu_a tan^2 th_a; Y-identity; dim(S_A cap S_Z) = 2 <-> t = 1.
* bnb2.py "12 N": ALL RESOLVED (15 patterns); "9 Y": ALL RESOLVED (31 patterns). (< 1 s each.)
* stress.py: L3 sphere bound (min -0.4999999999), L4 d.d = -w identity and w <= 4T(1-T)/(1+T)^2 <= 1/2, L8 own
  enumeration (94 patterns; 15 with |U*| > 12, 31 with |U*| > 9; only K(2,8),K(3,7),K(4,6),K(5,5) have bound >= 9 with
  |U*| >= 10; max 805/81 at K(3,7)), spanning blocks: budget+balance force tan*tan' = 1/9 (p = 2..5).
  NOTE (L6 wording): for T' > 1 the minimum of u_a + u_b under tan*tan' = T' is 1 (not attained), NOT 2T'/(1+T');
  the proof's separate sentence "if T' >= 1 then u_a + u_b >= 1" is what is true. Cosmetic: correct bound is
  u_a + u_b >= min(1, 2T'/(1+T')) >= 1/2 for t <= 1/2.

## VERDICT GF: correct
Checked: |y_a|^2 = 9c_a + 4||Eg_a||^2 = 1 (Lemma 1.1); off-diagonal 6 (E sum_a s_a g_a)^* = 6 (E psi)^* = 0 since
sum_a s_a g_a = Pi_A psi = psi; tr Omega = sum (1-9c_a) = 1; for w outside A and a ~ w the edge formula
<a|w> = 3 s_a s_w + 2<Eg_a|g_w> = y_a^*(s_w, g_w) gives Lambda_{N(w)}(s_w,g_w) = sum_{a in N} y_a <a|w> = (3 s_w, 2 E Pi_A g_w)
(non-neighbours have <a|w> = 0, so the sum is all of Pi_A g_w). tr Lambda^2 = 10 + 2 sum_{a<b}|y_a^* y_b|^2 = 81 + tr Omega^2,
sum_{a<b}(9c_a + 9c_b) = 81, 45 pairs => identity; tr Omega^2 <= (tr Omega)^2 = 1 for Omega >= 0, equality iff rank one.
In S18, Omega = 4(r - q/2)(r - q/2)^* (sum|alpha|^2 = 1, ||r - q/2|| = 1/2) is a rank-one projector. No positivity needed.
Numerics: general_frame.py re-run (point-C, point-B, 10_11_29: errors <= 8e-13, tr Omega^2 - 1 = -0.8268 in 10_11_29).

## VERDICT T1-RIGID: correct
t = 1 => r = q (||r - tq||^2 = t(1-t) = 0) => P_Q r = 0 => theta_y = 0. Then expansion of g_a in S_Y with the edge
formula <y|a> = 3 s_a s_y gives s_a = 3 s_a m_Y(a), so m_Y(a) = 1/3 (s_a > 0). L2: w = (s_y, 0), k = e_2, so
Lambda_{N(y)} = diag(3, |N|-3) and lambda_y = sum_{N(y)} u_a = |N(y)| - 3 in [0,1] is an integer. sum_y c_y lambda_y =
sum_a u_a m_Y(a) = 1/3, so mass 2/3 of Y has lambda_y = 0, i.e. N(y) = three rigid events. Equivalence t = 1 <=>
dim(S_A cap S_Z) = 2 also checked: x = a psi + sum b_j u_j + c q in S_Z forces b_j = 0 (Pi_Z u_j = m_j/2 != u_j) and
c(q - r) = 0. Uses positivity (s_a, s_y > 0), which is part of the S18 setting. Numerics: blow-ups t = 1, dim cap = 2,
8 rigid; Y-identity -2/3 exact (indep_s18.py). Also re-derived the general identity m_Y(a) = 1/3 + 4 nu_a tan^2 th_a
(from the Y-side frame sum_{y~a} z_y z_y^* x_a = (3s_a, 0), z_y = (3s_y, 2theta_y), x_a = (s_a, alpha_a)).

## VERDICT K2: correct
Thm 3.53(b): 2 <= min(10,|Y|) - 8 => |Y| >= 10, so Thm 3.55(a) applies (X = A). Its proof checks (H) for (A, W = third):
E g_x = (1/2)<q|g_x> q, Pi_A Pi_W Pi_A = P + (Pi_A - P - qq^*)/4, q in cap so Pi_W q = 0. Step 4 of Lemma 3.54 uses only
steps 1-3, which use only (H) + triangle-freeness (edge formula, masses 1/3, rank O = rank(Pi_A Pi_W Pi_A) = 9):
either a probability-0 event plus nine rigid ones, or exactly m = 2 deficient events => >= 8 rigid in all cases (no
positivity hypothesis needed). Thm 3.1 (three rigid => every other context >= 12 events, class count re-checked:
min over t in [0,1/12] of the class counts is 12) gives both other contexts >= 12. (10,10,12): Cor 3.56(1) gives the
two intersections with the 12-context; K2 excludes k = 2 between the two 10-contexts; Thm 3.53(b) gives k <= 2.
Consistent with blow-ups (k = 2 pair: 8 rigid, others 13 and 12).

## VERDICT THM-S18: correct (every step re-derived; three cosmetic misstatements, none affecting the logic)
Line-by-line:
* L1: sigma >= 0 with 8 terms <= 1/4 forces kappa = 1/2, sigma = 0 and each slack term 0 (coefficients 1/4, 3/4 > 0),
  so Pi_Z m_j = m_j, Pi_Z p_j = 0. q in A' cap Y'^perp is orthogonal to psi, u_j, v_j, so q in R; Q (Y-sector) is
  orthogonal to A' and v_j, so Q in R; Pi_Z maps T into T and is Hermitian, so it is reduced. Trine => F = 3/2 on T, E = 0 on
  C psi + T. ||E g||^2 = ||P_R g||^2/4 checked separately for A (E g_a = alpha_a(r - q/2), ||r - q/2||^2 = 1/4), Y
  (E w = P_Z'' w - w/2) and Z (E w = (qq^* + P_Q)w - w/2, a projector since q perp Q): no orthogonality of Q and Z'' needed.
* Edge formulas (valid on edges only, which is all that is used), sum|theta|^2 = ||P_Q(r - tq)||^2 <= t(1-t).
* L2: Lambda_{N(z)}(s_z,beta_z) = (3s_z, <q|Pi_A g_z>) = (3s_z, beta_z) and Lambda_{N(y)}(s_y,2theta_y) = (3s_y,0) (q perp S_Y);
  rank-one form; PSD of Lambda_N / Lambda_{A\N} with s > 0 gives |N_A(z)| in {2,3,4} (4 => all non-rigid inside),
  |N_A(y)| >= 3 (= 3 => three rigid).
* L3: Bloch algebra re-done (n_z = 9c - u, |d|^2 = 2 d_z = 4u, sum n = 8 zhat). For |N| = 3: D_N = zhat + kappa is on the
  Thales sphere so |D_N|^2 = 2 D_{N,z} = sum |d|^2 => pair sum 0. |N| = 2: D_N = 2 kappa, d.d = 2 - 2(u_a+u_b) <= 2(u_a+u_b).
  Cosmetic: "x.y = 2 sqrt P (sqrt P - 1)" should read x.y = 2|M|^2 - 2M_z >= 2|M|(|M|-1) >= -1/2 (M = midpoint).
* L4: <a|Pi_Z|b> = 3/4 s_a s_b + (t - 1/4) conj(alpha_a) alpha_b (a != b) = y_a^* G_t y_b/4. Opposite phases for t > 1/4,
  tan*tan = T, d.d = -4T(1-T)(1-u_a)(1-u_b) (re-derived and tested), w <= 4T(1-T)/(1+T)^2 <= 1/2 <=> (3T-1)^2 >= 0.
  Partners of a class lie in the 1-dim (G y)^perp => unique partner class, no self-partner for t > 1/4 => U* is a
  disjoint union of complete bipartite graphs. Rigid: e_1^* G y = cos(th)/3 > 0.
* L5: see T1-RIGID; general identity re-derived (m_Y(a) = 1/3 + 4 nu_a tan^2 th_a).
* L6: correct case split. Cosmetic: "u_a + u_b >= 2T'/(1+T')" holds only for T' <= 1 (for T' > 1 the infimum is 1); the
  next sentence (T' >= 1 => u_a + u_b >= 1, contradicting >= 5 non-rigid) is the true statement used there. For t < 1/4
  pairs have EQUAL phases and a class can be self-orthogonal, but L6 only uses u_a + u_b >= 1/2 per pair, so uncovered
  pairs form an intersecting family (star or triangle); K_{1,9} is impossible (balance + budget give 1 = 9; also the
  frame alone forces n_0 = -zhat, s_0 = 0). |U_Z| <= 8, |N(z)| <= 3 => 3|Z| >= 37.
* L7: slot count sum_z C(|N(z)|,2) = 3|Z| - 2E = X + 45 - |U_Z|; identity and the two bounds re-derived.
* L8: bound (17|U*| + 64 Delta)/81 re-derived (8T(1-T) increasing on [1/9,1/3]; product bound valid also when
  1 - u_a - u_b < 0); own enumeration confirms 805/81 and the four spanning blocks; D^{-1/2} argument re-derived
  (aa^* + bb^* = I in C^2 => orthonormal) and confirmed numerically (budget+balance => tan*tan' = 1/9).
* Conclusion: t <= 1/2 by L6, t >= 1/2 by L7+L8 (+L5 for spanning blocks); (a) for <= 4 non-rigid uses Thm 3.1 (3 rigid
  => >= 12), statement and class count re-checked.
Numerics: only S18 instances are the two blow-ups (8 rigid, t = 1, |Z| = 13): consistent; all identities verified by
independent code (indep_s18.py). No instance with >= 5 non-rigid events exists to test (b) directly.

## VERDICT DELTA-STAR: correct
It is L7 of THM-S18 (with L2-L4), re-derived above: 0 < w (T in (0,1) since t > 1/3, u < 1 by positivity), w <= 1/2.
sum_{covered} c(P) d.d = sum_{|N(z)|=2}(2 - 2u_a - 2u_b) (triangles contribute 0), sum_{all} d.d = 0 and d.d = -w on
U_Z give sum_{U_Z} w = sum_{2-nbhds}(2-2u_a-2u_b) - sum_cov (c(P)-1) d.d <= E + X/2 = (3|Z| - 45 + |U_Z|)/2.
Corollaries: U_Z empty => |Z| >= 15; |Z| = 11, |U_Z| = 12 would need all w = 0. (Valid in fact for t > 1/4 with w <= 0
allowed, but stated only for t > 1/3.) Untestable on examples (blow-ups have 2 non-rigid events); component identities
verified on blow-ups.

## VERDICT COR-OPEN: correct
k <= 2 (Thm 3.53(b)); k = 2 excluded by K2 since in each open partition some other context of A has <= 11 events
(or 10 in (10,10,12)); k = 1 with 8 blocks is exactly S18; A has <= 2 rigid events (Cor 3.2 in (10,10,x); Thm 3.1 in
(10,11,11), the 11-contexts being < 12), so >= 8 non-rigid and THM-S18(b) would give a context of >= 13 events, while
all contexts have <= 12. Nine blocks: sum (kappa - 1/2)^2 = 9/4 - sum kappa(1-kappa) = 1/4 - sigma. The positivity remark
is right (deleting probability-0 events keeps a realization; a resulting 9-context would force >= 33 events by Thm 1.2).
Consistent with 10_11_29 (both pairs of A: k = 1, nine blocks, no A-sector).

## VERDICT BNB-XCHECK: correct (computer-assisted, floating point with safe-side 1e-9 margins)
Re-ran bnb2.py: "12 N" ALL RESOLVED (15 patterns), "9 Y" ALL RESOLVED (31 patterns); pattern counts confirmed by own
enumeration. Enclosures checked: 8T(1-T) increasing on [1/9,1/3] (obj uses T0 and the max deficits => valid upper
bound of Phi); a' = T^2/a range; budget (with equality if no free event); balance as polygon inequality with block net
magnitude |p sin2th - q sin2th'| (opposite phases inside a block) and free capacity nf*2sqrt(x(1-x)) (concavity); tau
upper bound (free part UF/(1-UF) by convexity); N(T) = 24T^2/((3T+1)(9T-1)) = 1/(6t(1-t)) is decreasing in T, so testing
at T1 is safe; Y-inequality = Y-identity with all |N(y)| >= 4 (needs <= 2 rigid). Not directed-rounding interval
arithmetic, but every discard test has its EPS on the safe side. Redundant with L8 (budget-only bound + frame argument).
deltaq3.py n=11 re-run: min slack 1.5 at spanning blocks (as stated); dq12.out min 0.6429 at K(3,6) non-spanning.
