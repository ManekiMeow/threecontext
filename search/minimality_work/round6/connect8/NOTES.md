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
(.15,.02), (.15,.05), (.2,.02), (.2,.1), (.2,.2) and all nuX >= .2 tried; FAILS at (.05,.05), (.1,.05), (.1,.1), (.15,.15) (both contexts), and also at
(.02,.1), (.05,.15). These are sampled points only, at the maximal (d = 20) kappa, with a local optimizer as oracle: evidence, not a closed region. COMPLEX events: the quadratic certificate FAILS already at (.5,.25)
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

Checks of entries 3, 7, 8, 9 (19:01-19:03 UTC): check_rays.py (frame condition of C8-RAYS against eigenvalues on random p, q, K, t; star sizes), check_three.py (sympy
identities of C8-THREE; 12e6 random triples: largest c allowed 0.0833325 < 1/12), check_robust.py (all constants of C8-ROBUST in interval arithmetic: m0 = 0.062709,
Lambda = 150.50, t < 0.05668, 0.05754 + 0.00023 < m0; RPM == RPM' by sympy; RPM on 606 (pair, event) instances of the rlz.py rank-one cases, including
nu = 1 with negative overlaps and the complex blow-up: max excess 2.4e-15; random search at omega = 1/600: no violating event).
Entry times above were first written as guesses ahead of the clock; corrected to the file/clock times.

## entry 10 (written 19:04 UTC) sharpening of C8-RAYS, and C8-NEG, C8-RIGID (PROVED)
* One edge (p = q = 1 in (ii)): 8*8 >= (1-K)^2, so a D_X-edge needs -7 <= K_X <= 9, i.e. nu_X <= 1/7 or nu_X >= 1/3: D_X IS EMPTY for 1/7 < nu_X < 1/3.
  A star with k >= 2 leaves needs k(8+(1-K)^2) < 72. So e(D_X) <= 2 for nu_X <= 1/7, 0 for 1/7 < nu_X < 1/3, <= 5 for 1/3 <= nu_X <= 1/2.
* C8-NEG: an A-X edge with Re(3 + conj(r_a) f_x) <= 0 has 9 u_a u_x >= (1-u_a)(1-u_x), hence u_a + u_x >= 1/2 (|r_a||f_x| >= 3, |f_x|^2 <= 9u_x/(1-u_x) by C8-F).
  So (PM) can fail at a pair {a,a'} only if a or a' has an X-neighbour x' with u_a + u_x' >= 1/2 (resp. a'). (All negative edges of neg_detail.py satisfy it.)
* C8-RIGID: a rigid a in A has exactly four X-neighbours, of total u equal to 1, and one of them has A-degree >= 4 (X = Y and X = Z).
  Proof: lam_a = 0 gives f_X(a) = 1/3, i.e. sum_{N}u_x = m_a - 3 <= 2 (sum_X u = 2); m_a = 3 or 5 would give >= 3 rigid X-events, against Corollary 3.2. a is isolated
  in D_X, so its 4 neighbours cover nine events: sum (n_x - 1) >= 9.
* COVER (final numbers): for nu_X <= 1/2, sum_{n_x >= 4}(C(n_x,2) - 3) >= 45 - 33 - e(D_X) >= 7 (>= 10 if nu_X <= 1/7, >= 12 if 1/7 < nu_X < 1/3).

# FIRST VERSION OF THE FINAL REPORT (written 19:04 UTC; superseded by the FINAL REPORT at the end of this file)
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

## entry 11 (written 19:06 UTC) C8-ROBUST SHARPENED: omega_X = nu_X + kappa_X^2 > 1/170 (PROVED; supersedes the constant 1/600 of entry 9)
Notation of entry 9; suppose omega <= 1/170 and c = c_x >= 1/11 for some x (exists, as sum_x c_x = 1 with 11 events). For i != j in N(x):
  (1) A v_i.v_j <= -m + D(R_i+R_j),  A in [1/4 - 1/340, 1/4 + 1/170], m >= m0 = (9/11)(1 - omega0/(1/4 - omega0/2)) - 3/4 > 0.0487, d <= 0.3105, D <= 1/680.   (D = 0: contradiction at a
      pair with v_i.v_j >= 0, and for n = 3 below as well.)
 n <= 2: C8-TWO. n >= 5: as in entry 9 (9D < m0).
 n = 4. u_1 >= u_2,u_3,u_4. For i,j in {2,3,4}: R_i+R_j <= 9, so v_i.v_j < 0: v_2,v_3,v_4 are nonzero, pairwise at angles > 90 deg, so the three gaps lie in (90,180). v_1 lies in one gap, between v_i and
   v_j; k is the third index; angles theta_i + theta_j = gap < 180, so one of them is < 90, v_1.v_i > 0 say, and (1) gives R_1 + R_i >= m0/D >= 680 m0; with R_i <= 81/R_1 this gives
   R_1 >= R_lo > 30.4. Let b_i = max(0, v_1.v_i) <= D(R_1+R_i)/A, eta_i = max(0, 90 - theta_i), sin eta_i = b_i/(|v_1||v_i|). The gap (i,j) is >= 180 - eta_i - eta_j, so the other two are
   < 90 + eta_i + eta_j, and v_k.v_l >= -|v_k||v_l| (sin eta_i + sin eta_j) for l in {i,j} (sin(a+b) <= sin a + sin b; if a + b > 90 the bracket is >= 1). For l = the one with smaller |v_l|:
   v_k.v_l >= -|v_k|(b_i + b_j)/|v_1|. With (1) at (k,l), R_i+R_j, R_k+R_l <= 81/R_1, sqrt(R_k) <= 9/sqrt(R_1) (total u of 2,3,4 is <= 1-u_1):
   (2) m0 <= D [81/R_1 + (9/sqrt(R_1) + d)(2R_1 + 81/R_1)/(sqrt(R_1) - d)].
   Interval arithmetic: the right side is <= 0.04642 on [R_lo, 432], a contradiction. For R_1 >= 432 the last step of entry 9 (two of v_2,v_3,v_4 at an angle <= 120 deg, t <= 9/441) is a contradiction.
 n = 3. (C1) (complex): f sum c_i x_i = U/3, sum c_i y_i = 0 (f = 0 gives U = 0, d = 0, v = 0: contradicts (1)); U <= 3f^2 <= 33 omega. S = sum c_i v_i = U/(3f) + d(3-U)/9 is real, and
   sum_{i!=j} c_i c_j v_i.v_j = S^2 - sum c_i^2|v_i|^2 >= [U^2/(9f^2) - U/9] + (2dU/27)[(2-U)/f - sqrt U] + d^2(3-U)(2-U)/81 >= -f^2/36
   (c_i^2 R_i = c_i u_i <= u_i/9; sum c_i^2 x_i <= U/(27f) + U^{3/2}/27; sum c_i^2 <= (3-U)/81). By (1) the left side times A is <= -(m0 - 9DU/(1-U))(3-U)(2-U)/81. Contradiction for omega <= 1/170. QED
Checks: check_robust2.py (all constants, interval arithmetic; 1/170 passes, 1/165 fails with this argument), check_gap.py (gap lemma on 25239 random planar configurations, n = 3 estimate on
 2116 random solutions of C1), check_robust.py (RPM on 606 instances). Numerically (omega_probe.py) the pair inequalities admit c_x >= 1/11 only from omega = 0.0208 = 1/48 on.
Consequence with C8-KAPPA (kappa_X^2 <= 4 nu_X'): nu_Y + 4 nu_Z > 1/170 and nu_Z + 4 nu_Y > 1/170.
(The constant 1/170 is superseded by 1/50, entry 12.)

## entry 12 (written 19:14 UTC) C8-FIFTY (PROVED, unconditional; supersedes entries 9 and 11, shorter proof): omega_X = 4||Pi_X E l||^2 = nu_X + kappa_X^2 > 1/50
THEOREM. |A| = 10 with eight common trine planes, all probabilities positive, X another context with |X| = 11 (so H8, X in {Y,Z}). Then omega_X > 1/50.
Proof. Suppose omega <= 1/50. Claim: c_x < 1/11 for all x in X; this contradicts sum_X c_x = 1. Let c = c_x >= 1/11, N = N_A(x), n = |N|, p = |phi_x|^2 <= omega, F^2 = |f_x|^2 = p/c <= 11p <= 0.22.
 A phase of l makes f_x = F >= 0. a = 1/4 - nu >= 0.23 (nu <= omega). (RPM) in the form b(r_a,r_a') <= (omega-p)|r_a-r_a'|^2/4 for a != a' in N, with
 b(r,r') = c Re[(3+conj(r)F)(3+r'F)] - 3/4 + a Re(conj(r)r'), real, symmetric and real-affine in each argument.
 n <= 2: c <= 1/12 (C8-TWO).
 n >= 4: take four neighbours, u_1 the largest, sum u <= 1. Radon in C = R^2: disjoint I, J with m = sum_I alpha_i r_i = sum_J beta_j r_j (convex weights), 1 in I. Then
   b(m,m) = sum alpha_i beta_j b(r_i,r_j) <= (omega-p)V/4,  V = sum alpha_i beta_j|r_i-r_j|^2 = sum_I alpha|r|^2 + sum_J beta|r|^2 - 2|m|^2.
   LEMMA V <= 9 sqrt2. z = |r_1|/3, z_I = max over I minus 1 (0 if I = {1}), z_J = max over J (in units of 3), mu = |m|/3 <= z_J <= z. alpha_1 z <= mu + (1-alpha_1)z_I gives alpha_1 <= (mu+z_I)/(z+z_I), so
   V/9 <= z_I^2 + (mu+z_I)(z-z_I) + z_J^2 - 2mu^2 = z(z_I+z_J) - (z_J-mu)(z-z_J-mu) - mu(z_I+mu) =: v.
   If z >= 2z_J the last two terms are <= 0, and z^2 = u_1/(1-u_1), z_I^2 = u_I/(1-u_I) <= u_I/u_1 (same for J) give v <= (sqrt u_I + sqrt u_J)/sqrt(1-u_1) <= sqrt2 as u_I+u_J <= 1-u_1.
   If z < 2z_J: v <= z(z_I+z_J) + mu(z_J-2mu) <= z(z_I+z_J) + z_J^2/8, z_J^2 <= z z_J <= 1. With delta = 1-u_1 >= u_J, z^2 < 4z_J^2 gives (1-delta)^2 < 4 delta^2, delta > 1/3. Put u_J = q delta, u_I <= (1-q)delta, w = q(1-q) <= 1/4:
   (z z_I)^2 <= (1-q)/(1+q delta/(1-delta)) <= 2(1-q)/(2+q), (z z_J)^2 <= 2q/(3-q), so (z(z_I+z_J))^2 <= (6-4w+4sqrt(w(6+w)))/(6+w) <= (6+6w)/(6+w) + 2/5 <= 8/5 (AM-GM: 4sqrt(w(6+w)) <= 10w + (2/5)(6+w));
   v <= sqrt(1.6) + 1/8 < 1.391 < sqrt2. QED Lemma.
   On the other side b(m,m) >= min_t [c(3-tF)^2 + a t^2] - 3/4 = 9ca/(p+a) - 3/4 >= (9/11)(0.23)/(p+0.23) - 3/4 > (9 sqrt2/4)(1/50 - p) for 0 <= p <= 1/50 (convex in p, minimum of the difference 0.0021 at p = 0.0132). Contradiction.
 n = 3: (C1) reads sum_N chi(r_a) = 0, chi(r) = (3F Re r - |r|^2)/(9+|r|^2) <= (sqrt(1+F^2)-1)/2 <= F^2/4. If F = 0 all r_a = 0 and b = 9c - 3/4 > 0 contradicts (RPM). So F > 0. Entry 9's (RPM'): with A = 1/4 - nu + (p+omega)/2
   in [0.24 + p/2, 0.27], d = 3cF/A >= 1.0101F, v_a = r_a + d: A v_a.v_a' <= -[9c(1-p/A) - 3/4] + (omega-p)(|r_a|^2+|r_a'|^2)/4.
   (i) The three v's are not pairwise obtuse: otherwise one of them, v_2, has Re v_2 < 0 (three directions in a closed half-plane contain two at <= 90 deg), |r_2| >= d, and -chi(r_2) >= (d^2+3Fd)/(9+d^2) >= 0.439F^2; so the other two have
     chi > 0 (each is <= F^2/4), i.e. lie in the disc |r-3F/2| < 3F/2, where |arg v| < arcsin(1.5F/(d+1.5F)) <= arcsin 0.598 < 45 deg, so their product is > 0. Contradiction.
   (ii) So some pair has v_a.v_a' >= 0 and 9c(1-p/A) - 3/4 <= (omega-p)(|r_a|^2+|r_a'|^2)/4. By (C1) each chi(r) >= -F^2/2, so |r| <= F(3+sqrt27)/(2(1-F^2/2)) <= 4.605F and |r_a|^2+|r_a'|^2 <= 42.41F^2 <= 42.41*11p. But
     (9/11)(1 - p/(0.24+p/2)) - 3/4 > (1/50-p)*42.41*11p/4 on 0 <= p <= 1/50 (difference >= 0.0027, attained at p = 1/50). Contradiction. QED
 Consequences (C8-KAPPA): nu_X + 4nu_X'(1-nu_Y-nu_Z)/(1-nu_X) > 1/50 for both orders, so max(nu_Y,nu_Z) > 1/250. The method cannot pass omega = 1/48 (nu = omega): there b stops being positive definite at c = 1/11 (11 omega + nu = 1/4).
Checks (check_fifty.py, 19:12 UTC): both one-variable inequalities by interval arithmetic on 4000 subintervals (min 0.00212, 0.00271); V on 120000 random and near-extremal four-tuples: max 12.632 < 12.728 = 9 sqrt2, and the bound v at the best mu
 on 4e6 samples: max 1.414213 < sqrt2; n = 3 step (i): 158169 random pairwise obtuse triples, max of (sum chi)/F^2 = -0.84 < 0; (RPM) itself: check_robust.py (606 instances). C8-NEG: 8 negative edges, min u_a+u_x = 0.88 >= 1/2; C8-F: no excess.
 C8-UNC: the test realizations contain NO uncovered non-adjacent A-X pair in the rank-one cases, so this lemma is numerically untested (its proof is two lines).
* C8-S (PROVED): at least four X-events have c_x > 1/12, and each of them has n_x >= 3 and |f_x|^2 < 3. Proof: sum_X(12c_x - 1) = 1 and each term is < 1/3 (c_x < 1/9, no rigid X-event); C8-TWO and C8-F.

## entry 13 (written 19:15 UTC) C8-PMSUM without reality (PROVED, CONDITIONAL on (PM')); supersedes the real version in entry 9
(PM') for X: for every x in X and a != a' in N_A(x), Re sum_{x' in C_aa', x' != x} <g_a|g_x'><g_x'|g_a'> >= 0, i.e. b(r_a,r_a') <= 0. (Holds if all A-X overlaps are positive; the r_a may be complex.)
STATEMENT. H8, nu_X < 1/4, (PM') for X. Then (12c_x - 1)(1/4 - nu_X) <= |phi_x|^2 for every x in X, and hence 2nu_X + kappa_X^2 >= 1/4.
Proof. a = 1/4 - nu in (0,1/4], p = |phi_x|^2 = cF^2. Suppose (12c-1)a > p for some x. Then c > 1/12, so n >= 3 (C8-TWO) and F^2 < 3 (C8-F).
 n >= 4: Radon point m of four neighbours: b(m,m) <= 0, but b(m,m) >= 9ca/(p+a) - 3/4 > 0.
 n = 3: v_a = r_a + d, d = 3cF/(a+p): (a+p)v_a.v_a' = b(r_a,r_a') - (9ca/(a+p) - 3/4) < 0, so the v's are pairwise obtuse and F > 0 (F = 0 forces r = 0, v = 0). 12ca > a+p gives d > F/(4a) >= F. One v_2 has Re v_2 < 0, so
   |r_2| > F, Re r_2 < -F and -chi(r_2) >= (|r_2|^2+3F^2)/(9+|r_2|^2) >= 4F^2/(9+F^2) > F^2/3 (increasing in |r_2| as 3F^2 < 9). By (C1) the other two chi's sum to more than F^2/3 and each is <= F^2/4, so both are > 0, both r's lie in
   the disc |r-3F/2| < 3F/2, |arg v| < arcsin(1.5/2.5) < 45 deg, and v_1.v_3 > 0, a contradiction.
 Sum over the 11 events: 1/4 - nu = (12-11)(1/4-nu) <= sum p_x = nu + kappa^2. QED
Checks (check_pmc.py): step (i) on 268277 random pairwise obtuse triples with F^2 < 3, d > F: max (sum chi)/F^2 = -0.53 < 0. Per-event inequality on the 8 rlz.py cases with nu < 1/4: holds (8e-16), but they all have nu = omega = 0, so this
 tests only c_x <= 1/12.

# FINAL REPORT (connect8; written 19:15 UTC; working time 17:51-18:11 and 18:35-19:15; revised deadline 19:25 UTC)
RESULT. The target is NOT reached: eight common trine planes in (10,11,11), d = 20, 21, 22 (sub-case (i-gen) of Theorem 3.70), remain OPEN. All proofs below are by the author of this folder only; none has been refereed.
H8 = positive (10,11,11) realization with eight common trine planes; X in {Y,Z}, X' the other 11-context; omega_X = nu_X + kappa_X^2 = 4||Pi_X E l||^2.
PROVED, unconditional in H8:
 C8-RAYS (entries 3, 10). D_X-edges join two M_X-orthogonal rays. For nu_X <= 1/2, D_X is empty or one star plus isolated vertices: <= 2 edges (nu_X <= 1/7), none (1/7 < nu_X < 1/3), <= 5 (1/3 <= nu_X <= 1/2). As nu_Y + nu_Z <= 1, at least
   one of D_Y, D_Z is never connected, and neither is if A has a rigid event. So the connectivity route can only ever work for a context with nu_X > 1/2.
 C8-COVER, C8-RIGID, C8-WIDE (entries 1, 3, 10); C8-KAPPA, C8-BUDGET, C8-TS, C8-UNC (entry 2); C8-F, C8-TWO (entry 7); C8-RPM (entry 8); C8-NEG (entry 10); C8-S (entry 12).
 C8-FIFTY (entry 12). omega_X > 1/50 for X = Y and Z; hence max(nu_Y,nu_Z) > 1/250. (Replaces the constants 1/600 and 1/170 of entries 9 and 11.)
PROVED, conditional: C8-PMSUM (entry 13; needs (PM')): 2nu_X + kappa_X^2 >= 1/4 if nu_X < 1/4. C8-THREE (entry 7; needs reality and (PM)): degree 3 gives c_x <= 1/12 for nu_X <= 5/12.
REFUTED: "(PM) holds automatically" (negative overlaps and violations up to 0.36 in the nu = 1, |X| = 13 blow-ups of rlz.py; no such example is known inside H8).
NUMERICAL (guidance): no pair-level solution with |X| = 11 (1475 real and 518 complex random starts, best residual 1.289e-4); averaging certificate at sampled points for real positive pairs only.
CONJECTURE C8-PAIR: no pair (A,X) with |A| = 10, |X| = 11 has the eight-plane pair structure.
DEAD ENDS: connectivity of D_X for nu_X <= 1/2; quadratic averaging certificate for complex pairs and at several real points with nu_X <= 0.15; RPM alone beyond omega = 1/48; C8-BUDGET with C8-COVER alone; beta^2 > kappa^2 or B^2 >= 12c-1 for every event.
NEXT: couple the negative parts of C8-RPM globally (each pair now uses the whole budget sum |phi|^2); use C8-NEG to localise them; prove the averaging certificate for n_x >= 4 by interval branch and bound; use both contexts at nu_Y ~ nu_Z in [.05,.15].
CHECK SCRIPTS: check_c8.py, check_rays.py, check_three.py, check_robust.py, check_robust2.py, check_gap.py, check_fifty.py, check_pmc.py, neg_detail.py. The other scripts and logs are guidance.
