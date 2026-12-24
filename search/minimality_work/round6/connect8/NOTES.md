# connect8 NOTES (round 6): eight planes in (10,11,11), connectivity of D_Y / D_Z

START: 2026-12-24 17:51 UTC
DEADLINE: 2026-12-24 19:01 UTC (70 min working time)
PAUSE: externally paused about 18:11 - 18:35 UTC (24 min, no work). REVISED DEADLINE: 19:25 UTC.

## Log
- 17:51 started; reading CONTEXT2-6, exclusions/13 (3.52-3.83), round5 eightplanes.
- 17:58 read CONTEXT2-6, exclusions/13 (3.53-3.54, 3.56, 3.68-3.70, 3.73-3.76, 3.82-3.83), round5 eightplanes NOTES and
  VERDICTS. Setting "H8": positive (10,11,11) realization, eight common trine planes, A the 10-context, notation of
  Theorem 3.76(b) and EP-TAIL. Theorem 3.1 + Corollary 3.2: A has <= 2 rigid events, Y and Z have none.

## entry 1 (written about 18:00 UTC; the header first said 18:05) metric structure of D_X (PROVED; checks in entry 2)
C8-LEVEL. X in {Y,Z}, K_X = 3/(4 nu_X - 1), rho_a = |r_a| = sqrt(u_a/c_a) (so rho_a^2 = 9u_a/(1-u_a)).
 (a) every D_X-edge aa' has rho_a rho_a' = |K_X|, i.e. 81 u_a u_a' = K_X^2 (1-u_a)(1-u_a'), and u_a, u_a' > 0;
     nu_X = 1/4 => D_X has no edge; all D_X-neighbours of a vertex have the same u (rho = |K_X|/rho_a);
     nu_X > 1/4 => every component of D_X is bipartite (phase flips), and a component with an edge carries exactly
     two u-levels (one per side) or one (rho = sqrt K_X); nu_X < 1/4 => an odd cycle forces rho = sqrt|K_X| on it.
 (b) rigid A-events are isolated in BOTH D_Y and D_Z.
 Proof: Prop 3.75(f) with kappa_X = 0 (Prop 3.75(g), n_t = 8) at a pair without common X-neighbour:
 (3/4)s_a s_a' + (nu_X - 1/4) conj(lam_a) lam_a' = 0. Moduli: sqrt(u_a u_a') |4nu_X - 1| = 3 sqrt(c_a c_a').
C8-SPARSE. If nu_X <= 1/2 then |K_X| >= 3 and every D_X-edge has u_a + u_a' >= 1/2; D_X has no two disjoint edges
 (they would carry all of sum_A u = 1, leaving six rigid A-events, against Theorem 3.1); so D_X is empty, a star
 K_{1,k} (1 <= k <= 8, leaves on one u-level, k <= 1 + 8u_centre) or (only for nu_X < 1/4) a triangle, plus isolated
 vertices; a spanning star is impossible. Hence D_X is NEVER connected when nu_X <= 1/2.
C8-WIDE. If nu_X > 1/2 (K_X in (1,3)): every D_X-edge has u_a + u_a' >= 2K_X/(9 + K_X) > 1/5; at most four disjoint
 edges, four only if nu_X >= 5/6.
CONSEQUENCE (reduction of the target). nu_Y + nu_Z <= 1 (Lemma 3.74(d)), so at most one context has nu > 1/2. The GP8
 route (Theorem 3.76(c)) can therefore only work for that context, and only if A has no rigid event; D_X connected
 would also force A to carry only two u-values. In the regime max(nu_Y, nu_Z) <= 1/2, and whenever A has a rigid
 event, NEITHER D_Y NOR D_Z is connected: the target "D_Y or D_Z connected" is unreachable there, and H8 must be
 excluded by another mechanism (covering: >= 45 - e(D_X) >= 37 pairs of A have a common X-neighbour).

## entry 2 (written 18:06 UTC; the header first said 18:12) more PROVED lemmas + numerical checks (check_c8.py, all pass)
C8-KAPPA (any d). tau_Y^2 <= (1 - nu_Y - nu_Z)/(1 - nu_Y), hence kappa_Y^2 = 4 nu_Z tau_Y^2 <= 4 nu_Z (1 - nu_Y - nu_Z)/(1 - nu_Y)
 (<= 1 - nu_Y); equality iff dim R = 3, i.e. d = 20. Same with Y <-> Z. Proof: yh2 is a unit vector orthogonal to yh1
 and to l (Theorem 3.76(b)(3)), so tau_Y = |<yh2|zh1>| <= ||P zh1|| with P the projector onto R minus span(yh1, l);
 span(yh1, l) has the orthonormal basis yh1, (l - sqrt(nuY) yh1)/sqrt(1 - nuY), and <yh1|zh1> = 0,
 <l - sqrt(nuY) yh1|zh1> = sqrt(nuZ); so ||P zh1||^2 = 1 - nuZ/(1 - nuY). If dim R = 3 the orthogonal complement of
 span(yh1, l) in R is the line C yh2 (nuY < 1), so equality.
C8-BUDGET. For every y in Y: 4 c_y (n_y - 3 - U_y)(1 - U_y) <= kappa_Y^2 B_y^2. Hence
 sum_{y: n_y >= 4} 4 c_y (n_y - 3 - U_y)(1 - U_y) <= kappa_Y^2 sum_{n_y >= 4} B_y^2 <= 4 nu_Z(1 - nu_Y - nu_Z)/(1 - nu_Y).
 Proof: COL c(n-3-U) = kappa B Phi - (1-U) Phi^2 <= kappa^2 B^2/(4(1-U)) for U < 1 (maximum over Phi); 0 <= U_y <= 1;
 if U_y = 1 or n_y <= 3 the left side is <= 0.
C8-TS (X-side analogue of C8-SPARSE). If x != x' in X have disjoint A-neighbourhoods then, with t_x = P_R g_x,
 ||t_x|| ||t_x'|| >= 3 s_x s_x' / max(1, |4 nu_X - 1|); for nu_X <= 1/2: ||t_x|| ||t_x'|| >= 3 s_x s_x'.
 Proof: EP-YGRAM at an empty common neighbourhood: (3/4) s s' = -(nu - 1/4) conj(a)a' + conj(b)b'/4, and
 |(nu-1/4) conj(a)a' - conj(b)b'/4| <= max(|nu - 1/4|, 1/4)(|a||a'| + |b||b'|) <= max(..)||t|| ||t'||.
 Consequence: with omega_x = ||t_x||^2/c_x (sum_x c_x omega_x = dim X_R = 2), the X-events with omega_x < 3 have
 pairwise intersecting A-neighbourhoods and carry mass >= 1/3 (nu_X <= 1/2).
C8-UNC (H8 form of the verified uncovered-pair lemma R3-U3). If a in A, x in X are not adjacent and have no common
 neighbour in the third context W, then 3 s_a s_x + conj(lam_a) phi_x = 0, so rho_a |Phi_x| = 3 s_x. In particular every
 X-event not adjacent to a rigid a has a common W-neighbour with a. Proof: <g_a|F|g_x> = 0 gives
 <g_a|E|g_x> = -(3/2)s_a s_x, and <g_a|E|g_x> = conj(lam_a)<h|Pi_X g_x> = conj(lam_a) phi_x/2.
C8-COVER (counting consequence). If nu_X <= 1/2: sum_x C(n_x, 2) >= 45 - e(D_X) >= 37, i.e.
 sum_x (C(n_x,2) - 3) >= 4 + sum_{n_x <= 2}(3 - C(n_x,2)) - [e(D_X) - 8]: X has A-degree excess (at least two events of
 A-degree >= 4, or one of degree >= 5), all in X_+ (EP-COLROW), constrained by C8-BUDGET.
TRIANGLE CASE (nu_X < 1/4): its three vertices sit on rho^2 = |K_X|, u = |K_X|/(9 + |K_X|) > 1/4 each, so
 3|K_X|/(9+|K_X|) <= 1, |K_X| <= 9/2, nu_X <= 1/12.
CHECKS (check_c8.py, 18:03 UTC): part 1 scans: min(u+u') on the curve = 2K/(9+K) (err 1e-14), >= 1/2 for K >= 3,
 star bound k <= 1+8u0 exact, spanning star always violated, 20000 random u-vectors: no two disjoint |K|>=3 pairs;
 part 2 (15 synthetic models d = 20,21,22 from round5 check_tail.synth): kappa/tau bounds hold (<= 1.8e-15), equality
 at d = 20 (2.6e-15), C8-TS inequality and the EP-YGRAM entry (1.9e-14) on 825 pairs; part 3 (rlz.py, 7 realizations,
 12 rank-one (A,X) cases): (T2) entry at all 1080 ordered pairs (7.9e-16), C8-TS general form on the 154 disjoint
 X-pairs (holds, attained with equality to 5.8e-16), C8-BUDGET general form 4c(n-3-U)(1-U) <= |<w|g>|^2 (149 events,
 2.4e-15). No test realization has a D_X-edge (C8-LEVEL is vacuous there, as for Theorem 3.76(c)).

## entry 3 (18:40 UTC) C8-RAYS: sharper form of C8-SPARSE (PROVED; supersedes the star/triangle bounds of entry 1)
Put y_a = (3 s_a, lam_a) in C^2 (unit vectors, sum_A y_a y_a^* = Delta := diag(9,1)), M_X = diag(1/12, nu_X - 1/4).
(T2) at a != a': <g_a|Pi_X|g_a'> = y_a^* M_X y_a'. So a D_X-edge means y_a^* M_X y_a' = 0, and all D_X-neighbours of a lie on
ONE line of C^2 (the M_X-orthogonal of y_a). A component with an edge therefore has p events on a line Ce and q on a line
Ce'; p ee^* + q e'e'^* <= Delta. With t = rho^2, t' = rho'^2, tt' = K^2, c = 1/(9+t), c+u = (1+t)/(9+t):
  (i) e = e' (only for nu_X < 1/4, t = |K| > 3): p(1+t) <= 9+t, so p < 3: NO triangle, NO odd cycle, only one edge.
  (ii) e != e': (9+t-p(1+t))(9+t'-q(1+t')) >= pq(1-K)^2; for a star (p=1): q(8+(1-K)^2) + 8(q-1)t' <= 72.
Hence for nu_X <= 1/2: D_X is empty or ONE star with k leaves (plus isolated vertices), k <= 5 if 1/4 < nu_X <= 1/2 (K >= 3),
k <= 2 if nu_X < 1/4 (K < -3), empty if nu_X = 1/4. So X covers at least 40 (resp. 43, 45) of the 45 pairs of A.
(The triangle bound nu_X <= 1/12 of entry 2 is superseded: the triangle is impossible since sum s lam = 0 forces u <= 1/4.)

## entry 4 (written about 18:43 UTC) GUIDANCE (NUMERICAL, not a proof): pair-level probe pair_probe.py
Eliminating Y, the pair (A,Z) of H8 is: orthonormal bases of S_A = (psi,u_j,l), S_Z = (psi,v_j,zh1,zh2) with G o K = 0,
G = <a|z>, K = <a|Pi_Y|z>, G + 2K = rank two = (3 s_a s_z + conj(lam_a) phi_z). Real case, nu and kappa^2 <= 1 - nu free,
random starts (no supports enumerated): |Z| = 11: 1475 runs, 0 solutions, best residual 1.289e-4 (recurring);
|Z| = 12: 1221 runs, 62 solutions, all with nu = kappa = 0 (point splits of H33: the known (10,12) pairs). So a PAIR-LEVEL exclusion
of |Z| = 11 is plausible (evidence only for real pairs), and no connectivity of D_Y, D_Z may be needed.
IDEA (robust Lemma 3.54): r_a = lam_a/s_a, f_z = phi_z/s_z. <g_a|g_z> = s_a s_z (3 + conj(r_a) f_z) on edges. If all terms of
 sum_{z in C_aa'} <g_a|g_z><g_z|g_a'> = s_a s_a' (3/4 + (nu-1/4) conj(r_a) r_a') are positive, each single z obeys
 c_z (3 + r_a f)(3 + r_a' f) <= 3/4 + (nu - 1/4) r_a r_a'  for all a != a' in N(z)   (PM).
 For nu <= 1/4 and two neighbours with r_a f, r_a' f >= 0 this gives c_z <= 1/12; sum c_z = 1 with 11 events needs c_z > 1/12.

## entry 5 (written about 18:45 UTC) PROMISING ROUTE (numerical so far): averaging certificate from the pair-mass bound
For z put f = phi_z/s_z = alpha + beta (alpha = sqrt(nu) a_z/s_z, beta = kappa b_z/s_z, both real in the gauge of z). Weights w_a = c_a(3 + r_a f)
(a in N(z)) sum to 1, sum w_a r_a = alpha, and EP-TAIL(ii) reads 1/c_z = 9 + alpha^2/nu + beta^2/kappa^2 + 4 alpha beta. With the probabilities c_z:
E[alpha^2] = nu, E[beta^2] = kappa^2, E[alpha beta] = 0 (orthonormality of psi, zh1, zh2), so E[1/c] = 11.
Under (PM) (all overlaps positive, real case) the numerics (pm_probe2.py) give: n_z = 2: c_z <= 0.45/11; n_z = 3: c_z <= 1/12
for nu <= 5/12 or so; n_z >= 4: c_z up to 1/9, but only with large |beta|.
AIM: p1, p2, p3 with p1 + p2 < 3 and p1 alpha^2/nu + p2 beta^2/kappa^2 + p3 alpha beta >= 3 for every admissible event; averaging over Z then
gives 3 <= p1 + p2 < 3, a contradiction.

## entry 6 (written about 18:48 UTC) NUMERICAL: the averaging certificate exists with large slack for nu >= 0.2 (lp_probe.py, real case, (PM) assumed)
min p1+p2 (needs < 3) at (nu, kappa^2 = 1 - nu): 2.34 (0.2), 1.96 (0.25), 1.38 (0.33), 1.16 (0.4), 1.05 (0.5), 1.01 (0.7); at kappa^2 = (1-nu)/2:
1.33 (0.25), 1.04 (0.4), 1.01 (0.5). It FAILS (> 4) at nu = 0.1, kappa^2 in {0.45, 0.9} and nu = 0.02, kappa^2 = 0.98. Next: use whichever of Y, Z works, with
kappa_Y^2 <= 4 nu_Z(1-nu_Y-nu_Z)/(1-nu_Y) (C8-KAPPA). Still open: (PM) needs positive overlaps; real case only so far; no rigorous proof yet.

## entry 7 (written 18:54 UTC) guidance results + PROVED per-event lemmas (robust Lemma 3.54 step c_z <= 1/12)
GUIDANCE. Complex pair-level probe (pair_probe_cx.py): |Z| = 11: 518 runs, 0 solutions, best residual again 1.289e-4; |Z| = 12: 319 runs, 37 solutions,
all nu = kappa = 0. Map of the real averaging certificate at maximal kappa (map_all.log): exists at (nuX, nuOther) = (.02,.02), (.03,.01), (.05,.02), (.1,.02),
(.15,.02), (.15,.05), (.2,.02), (.2,.1), (.2,.2) and all nuX >= .2 tried; FAILS at (.05,.05), (.1,.05), (.1,.1), (.15,.15) (both contexts), so the
real positive case is numerically closed except near nuY ~ nuZ in about [.04,.17]. COMPLEX events: the quadratic certificate FAILS already at (.5,.25)
(lower bound 3.67 > 3): four neighbours with r_a pairwise at angle >= 90 deg in C evade (PM).
Setting for the lemmas: H8, X in {Y,Z}, x in X, n = n_x, f = phi_x/s_x, r_a = lam_a/s_a, c_a = 1/(9+|r_a|^2).
C8-F (no extra hypothesis). |phi_x|^2 <= u_x, i.e. |f|^2 <= 1/c_x - 9. Proof: phi_x = 2<h|g_x> = 2<El|g_x> = 2<l|E g_x>, |.| <= 2||E g_x|| = sqrt(u_x).
C8-TWO (no extra hypothesis). n_x <= 2 => c_x <= 1/12; n_x = 1 => c_x <= 1/33. Proof: s_x = <g_x|psi> = sum_{a in N} <g_x|g_a> s_a gives (C1)
 sum_N c_a (3 + Re(r_a conj f)) = 1. For fixed |f|, max over r of (3 + |r||f|)/(9+|r|^2) = (1 + sqrt(1+|f|^2))/6 (at |r| = 3(sqrt(1+f^2)-1)/|f|). So
 1 <= n(1+sqrt(1+|f|^2))/6: |f|^2 >= 3 for n = 2, >= 24 for n = 1; use C8-F.
C8-THREE (real pair with (PM), nu_X <= 5/12). n_x = 3 => c_x <= 1/12.
 (PM): c_x (3 + r_a f)(3 + r_a' f) <= 3/4 + (nu - 1/4) r_a r_a' for a != a' in N(x) (true if the r_a, f_x are real and all A-X edges have <g_a|g_x> > 0).
 Proof. Suppose c_x > 1/12; f^2 < 3 by C8-F; f >= 0 by the sign gauge. (PM) with c > 1/12 (left side >= 0) gives, for all pairs in N,
   (***) 3f(r_i + r_j) + tau r_i r_j < 0,  tau = f^2 + 3 - 12 nu.   So f = 0 needs tau r_i r_j < 0 for all three pairs: impossible for three reals
 if tau >= 0 (two have product >= 0); f = 0, tau < 0: all products > 0, but (C1) at f = 0 is sum r_i^2/(9+r_i^2) = 0. So f > 0. (C1) for n = 3 reads
   sum_i chi(r_i) = 0, chi(r) = (3 f r - r^2)/(9 + r^2).   chi < 0 on r < 0; on r > 0, chi > 0 iff r < 3f. -chi(-b) =: m(b) = (3fb+b^2)/(9+b^2)
 is increasing for 0 < b < 3(1+sqrt(1+f^2))/f, in particular on 0 < b <= 3/f, the range allowed by 3 + r f >= 0.
 tau > 0: two r_i >= 0 violate (***). If all r_i < 0 then sum chi < 0. So r = (a, -b, -d), a >= 0 (a = 0 gives sum < 0), b, d > 0, and (***) for (a,-b):
   3f(a - b) < tau a b, i.e. b > b0 := 3fa/(3f + tau a), same for d. tau <= T := f^2 + 3, so b, d > b1 := 3fa/D, D = 3f + T a, b1 < a.
   m(b1) = f^2 a (D + a)/(D^2 + f^2 a^2). Claim chi(a) <= 2 m(b1), which contradicts chi(a) = m(b) + m(d) > 2 m(b1): for a >= 3f trivial; else it is
   (3f - a)(D^2 + f^2a^2) <= 2 f^2 (D + a)(9 + a^2); with a = f s, F = f^2 the difference is 3 f^3 G, G = 9 + 9s - (F^2+3F+3)s^2 + (F^2+5F+3)s^3.
   For s >= 1 G >= 9; for s in [0,1], G >= 9 - (F^2+3F+3) s^2(1-s) >= 9 - 21*(4/27) > 0 (F < 3).
 tau <= 0: write t = |tau| = 12 nu - 3 - f^2 < 2 (nu <= 5/12, f > 0). (***): 3f(r_i + r_j) < t r_i r_j. Two neighbours >= 0: both > 0 and, with X_i = 3f/r_i, X_i + X_j < t < 2.
   chi(r) = f^2 (X - 1)/(X^2 + f^2). If X_i > 1 then X_j < 2 - X_i in (0,1), |X_j - 1| > X_i - 1, X_j < X_i, so chi(r_i) + chi(r_j) < 0; if both X <= 1, both
   chi <= 0, and < 0 for one of them since X_i + X_j < 2. A third neighbour > 0 has X_k + X_i < 2 for the largest X_i, so chi(r_k) < 0 if X_i > 1 and <= 0 otherwise; one <= 0 has chi <= 0. So
   sum chi < 0, a contradiction. Exactly one neighbour a >= 0: a = 0 gives sum < 0; a > 0: (***) with -b: 3f(b - a) > t a b >= 0, so b > a, d > a and
   chi(a) < (3fa + a^2)/(9 + a^2) = m(a) <= m(b), contradiction to chi(a) = m(b) + m(d). None >= 0: sum < 0. QED

## entry 8 (written 18:56 UTC) (PM) IS NOT AUTOMATIC; an UNCONDITIONAL replacement (RPM) (PROVED)
neg_detail.py: in the rlz.py rank-one eight-plane cases with nu = 1 (|X| = 13, blow-ups) there ARE negative A-X overlaps (2 per case) and (PM) fails
(8-9 pairs, excess up to 0.36); for nu = 0 all overlaps are positive. So every use of (PM) is CONDITIONAL (C8-THREE, entries 5-7).
C8-RPM (no reality, no positivity). H8, X in {Y,Z}, x in X, f = phi_x/s_x, a != a' in N_A(x):
   c_x |3 + conj(f)(r_a + r_a')/2|^2 <= 3/4 + (nu - 1/4) Re(conj(r_a) r_a') + (nu + kappa^2)|r_a - r_a'|^2/4.
 Proof. (T2) at a != a': sum_{x' in C_aa'} G_ax' conj(G_a'x') = s_a s_a' (3/4 + (nu-1/4) conj(r_a) r_a'), G_ax' = s_a(3 s_x' + conj(r_a) phi_x').
 With p = 3 s_x' > 0, z = conj(r_a) phi_x', w = conj(r_a') phi_x': Re (p+z)(p+conj w) = p^2 + p Re(z+w) + Re(z conj w) >= Re(z conj w) - |z+w|^2/4
 = -|z-w|^2/4 = -|r_a - r_a'|^2 |phi_x'|^2/4. Use this for x' != x and sum_{x' != x}|phi_x'|^2 <= nu + kappa^2 - |phi_x|^2; the term
 |r_a - r_a'|^2|phi_x|^2/4 moved to the left completes Re(3+z)(3+conj w) + |z-w|^2/4 = |3 + (z+w)/2|^2. QED

## entry 9 (written 19:01 UTC) C8-ROBUST (PROVED, UNCONDITIONAL): explicit robust version of Lemma 3.54 in H8
THEOREM. H8, X in {Y,Z}, omega = nu_X + kappa_X^2 (= sum_x |phi_x|^2). Then omega > 1/600. With C8-KAPPA: nu_X + 4 nu_X' > 1/600 for both orders.
Proof. Suppose omega <= 1/600; we show c_x < 1/11 for every x, against sum_x c_x = 1, |X| = 11. Let c = c_x >= 1/11, phi = |phi_x|, f = phi/s_x, gauge f >= 0
 (rotate all r_a by the phase of phi_x), r_i = r_{a_i} in C = R^2, x_i = Re r_i, R_i = |r_i|^2 = 9u_i/(1-u_i), n = n_x. phi^2 <= omega, f^2 = phi^2/c <= 11 omega.
 (RPM'), i.e. C8-RPM with |r+-r'|^2 expanded: A r_i.r_j + B(x_i + x_j) + C <= D(R_i + R_j) for i != j in N, where
   A = 1/4 - nu + (phi^2+omega)/2 in [1/4 - omega/2, 1/4 + omega], B = 3 s_x phi, C = 9c - 3/4, D = (omega - phi^2)/4 <= omega/4.
 With v_i = r_i + d e, d = B/A <= sqrt(omega)/A (e = unit real direction): A v_i.v_j <= -m + D(R_i+R_j), m = C - B^2/A = 9c(1 - phi^2/A) - 3/4
   >= (9/11)(1 - omega/(1/4 - omega/2)) - 3/4 >= 0.0627 =: m0 (omega <= 1/600); d <= 0.1639.
 n <= 2: c <= 1/12 by C8-TWO.
 n >= 5: drop a neighbour with the largest u; four others give four vectors v_i in the plane, two of them with v_i.v_j >= 0 (a gap <= 90 deg). For two
   neighbours other than the largest, 2u + v <= 1 (u >= v), so R_i + R_j <= 9 (convexity of 9u/(1-u); vertices (1/2,0), (1/3,1/3)). 0 <= -m0 + 9 omega/4 < 0: contradiction.
 n = 4: again some pair has v_i.v_j >= 0, so R_i + R_j >= 4 m0/omega > 150.4 > 9; so the pair contains the neighbour 1 of largest u, and R_j <= 81/R_1
   (u_1 + u_j <= 1), R_1 + 81/R_1 > 150.4, R_1 > 149.8. So the other three have total u at most t = 1 - u_1 = 9/(9+R_1) < 0.0567.
 n = 3: (C1) is U = 3 f sum c_i x_i <= f sqrt(U(3-U)) (c_i|r_i| = sqrt(u_i(1-u_i))/3, Cauchy-Schwarz), so U <= 3 f^2 <= 33 omega <= 0.055 < t.
 n = 3, 4, last step: three neighbours with total u <= t < 0.0567. Two of the three v's make an angle <= 120 deg (or one vanishes), so
   A v_i.v_j >= -(A/2)|v_i||v_j| >= -(A/2)(3 sqrt(t/(2-t)) + d)^2 >= -0.0577 (sqrt(u/(1-u)) is concave for u < 1/4), while A v_i.v_j <= -m0 + D(R_i+R_j) <= -0.0627 + 0.0003. Contradiction. QED
 So Lemma 3.54's conclusion persists in an explicit neighbourhood of (T3) (nu = kappa = 0), without reality, positivity or (T3).
C8-PMSUM (CONDITIONAL: real pair with (PM)). If nu_X < 1/4 then kappa_X^2 >= 1/4 - 2 nu_X. Proof: for n_x >= 3, (PM) is A' r_i r_j + 3 s phi (r_i + r_j) + 9c - 3/4 <= 0,
 A' = 1/4 - nu + phi^2 > 0; if phi^2 < (12c-1)(1/4-nu) then 9c - 3/4 > 9c phi^2/A', so the shifted reals v_i have pairwise negative products: impossible for
 three reals. So phi_x^2 >= (12 c_x - 1)(1/4 - nu) (trivial for n_x <= 2 by C8-TWO); sum over X: nu + kappa^2 >= (12 - 11)(1/4 - nu). QED

Checks of entries 3, 7, 8, 9 (19:02-19:06 UTC): check_rays.py (frame condition of C8-RAYS against eigenvalues on random p, q, K, t; star sizes), check_three.py (sympy
identities of C8-THREE; 12e6 random triples: largest c allowed 0.0833325 < 1/12), check_robust.py (all constants of C8-ROBUST in interval arithmetic: m0 = 0.062709,
Lambda = 150.50, t < 0.05668, 0.05754 + 0.00023 < m0; RPM == RPM' by sympy; RPM on 606 (pair, event) instances of the rlz.py rank-one cases, including
nu = 1 with negative overlaps and the complex blow-up: max excess 2.4e-15; random search at omega = 1/600: no violating event).
Entry times above were first written as guesses ahead of the clock; corrected to the file/clock times.

## entry 10 (19:06 UTC) sharpening of C8-RAYS, and C8-NEG, C8-RIGID (PROVED)
* One edge (p = q = 1 in (ii)): 8*8 >= (1-K)^2, so a D_X-edge needs -7 <= K_X <= 9, i.e. nu_X <= 1/7 or nu_X >= 1/3: D_X IS EMPTY for 1/7 < nu_X < 1/3.
  A star with k >= 2 leaves needs k(8+(1-K)^2) < 72. So e(D_X) <= 2 for nu_X <= 1/7, 0 for 1/7 < nu_X < 1/3, <= 5 for 1/3 <= nu_X <= 1/2.
* C8-NEG: an A-X edge with Re(3 + conj(r_a) f_x) <= 0 has 9 u_a u_x >= (1-u_a)(1-u_x), hence u_a + u_x >= 1/2 (|r_a||f_x| >= 3, |f_x|^2 <= 9u_x/(1-u_x) by C8-F).
  So (PM) can fail at a pair {a,a'} only if a or a' has an X-neighbour x' with u_a + u_x' >= 1/2 (resp. a'). (All negative edges of neg_detail.py satisfy it.)
* C8-RIGID: a rigid a in A has exactly four X-neighbours, of total u equal to 1, and one of them has A-degree >= 4 (X = Y and X = Z).
  Proof: lam_a = 0 gives f_X(a) = 1/3, i.e. sum_{N}u_x = m_a - 3 <= 2 (sum_X u = 2); m_a = 3 or 5 would give >= 3 rigid X-events, against Corollary 3.2. a is isolated
  in D_X, so its 4 neighbours cover nine events: sum (n_x - 1) >= 9.
* COVER (final numbers): for nu_X <= 1/2, sum_{n_x >= 4}(C(n_x,2) - 3) >= 45 - 33 - e(D_X) >= 7 (>= 10 if nu_X <= 1/7, >= 12 if 1/7 < nu_X < 1/3).

# FINAL REPORT (connect8; 19:08 UTC; revised deadline 19:25 UTC; about 53 min of working time)
SUMMARY. The target (eight planes excluded in (10,11,11), d = 20, 21, 22) is NOT reached. H8 = positive (10,11,11) realization with eight common trine planes.
 1. The route "prove D_Y or D_Z connected" is closed for at least one context: nu_Y + nu_Z <= 1, and for nu_X <= 1/2 the graph D_X is empty or one star with <= 5
    leaves (C8-RAYS), so it is never connected in any H8 realization. H8 must be excluded by showing that 11 X-events cannot cover (nearly) all pairs of A.
 2. PROVED, unconditional: C8-RAYS, C8-KAPPA, C8-BUDGET, C8-COVER/RIGID, C8-TWO (with C8-F), C8-RPM (with C8-NEG), C8-ROBUST (nu_X + kappa_X^2 > 1/600 for X = Y, Z: explicit robust
    Lemma 3.54), C8-TS, C8-UNC.
 3. PROVED under the extra hypothesis (PM) for a real pair: C8-THREE (degree 3 => c_x <= 1/12 for nu_X <= 5/12), C8-PMSUM (kappa_X^2 >= 1/4 - 2nu_X). (PM) is not automatic.
 4. NUMERICAL: no pair-level solution with |X| = 11 (real 1475, complex 518 random starts; same residual 1.289e-4), while |X| = 12 gives the H33 point splits; an averaging
    certificate p1 alpha^2/nu + p2 beta^2/kappa^2 + p3 alpha beta >= 3, p1+p2 < 3 exists (local search) for real positive pairs at all tried nu_X >= 0.2, not for complex ones.
OPEN: the exclusion itself; a pair-level proof that |X| >= 12 (conjecture C8-PAIR).
DEAD ENDS: (1) connectivity of D_X for nu_X <= 1/2 (false there); (2) (PM) as a fact (negative overlaps occur in the nu = 1 blow-ups); (3) the quadratic averaging certificate for
 complex pairs, and for real ones near nu_Y ~ nu_Z in [.05,.15]; (4) RPM alone beyond omega ~ 0.021 (numerical threshold for "c_x < 1/11 for all x"); (5) budget alone: three or four
 degree-4 events with U_x ~ 0.4 satisfy C8-BUDGET.
FILES: NOTES.md, check_c8.py, check_rays.py, check_three.py, check_robust.py (checks of proofs); pair_probe.py, pair_probe_cx.py, pm_probe.py, pm_probe2.py, lp_probe.py, lp_map.py, lp_rpm.py,
 beta_probe.py, p124_probe.py, omega_probe.py, neg_detail.py (guidance), logs *.log.
