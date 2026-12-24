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

## entry 4 (18:47 UTC) GUIDANCE (NUMERICAL, not a proof): pair-level probe pair_probe.py
Eliminating Y, the pair (A,Z) of H8 is: orthonormal bases of S_A = (psi,u_j,l), S_Z = (psi,v_j,zh1,zh2) with G o K = 0,
G = <a|z>, K = <a|Pi_Y|z>, G + 2K = rank two = (3 s_a s_z + conj(lam_a) phi_z). Real case, nu and kappa^2 <= 1 - nu free,
random starts (no supports enumerated): |Z| = 11: 1475 runs, 0 solutions, best residual 1.289e-4 (recurring);
|Z| = 12: 1221 runs, 62 solutions, all with nu = kappa = 0 (point splits of H33: the known (10,12) pairs). So a PAIR-LEVEL exclusion
of |Z| = 11 is plausible (evidence only for real pairs), and no connectivity of D_Y, D_Z may be needed.
IDEA (robust Lemma 3.54): r_a = lam_a/s_a, f_z = phi_z/s_z. <g_a|g_z> = s_a s_z (3 + conj(r_a) f_z) on edges. If all terms of
 sum_{z in C_aa'} <g_a|g_z><g_z|g_a'> = s_a s_a' (3/4 + (nu-1/4) conj(r_a) r_a') are positive, each single z obeys
 c_z (3 + r_a f)(3 + r_a' f) <= 3/4 + (nu - 1/4) r_a r_a'  for all a != a' in N(z)   (PM).
 For nu <= 1/4 and two neighbours with r_a f, r_a' f >= 0 this gives c_z <= 1/12; sum c_z = 1 with 11 events needs c_z > 1/12.

## entry 5 (18:52 UTC) PROMISING ROUTE (numerical so far): averaging certificate from the pair-mass bound
For z put f = phi_z/s_z = alpha + beta (alpha = sqrt(nu) a_z/s_z, beta = kappa b_z/s_z, both real in the gauge of z). Weights w_a = c_a(3 + r_a f)
(a in N(z)) sum to 1, sum w_a r_a = alpha, and EP-TAIL(ii) reads 1/c_z = 9 + alpha^2/nu + beta^2/kappa^2 + 4 alpha beta. With the probabilities c_z:
E[alpha^2] = nu, E[beta^2] = kappa^2, E[alpha beta] = 0 (orthonormality of psi, zh1, zh2), so E[1/c] = 11.
Under (PM) (all overlaps positive, real case) the numerics (pm_probe2.py) give: n_z = 2: c_z <= 0.45/11; n_z = 3: c_z <= 1/12
for nu <= 5/12 or so; n_z >= 4: c_z up to 1/9, but only with large |beta|.
AIM: p1, p2, p3 with p1 + p2 < 3 and p1 alpha^2/nu + p2 beta^2/kappa^2 + p3 alpha beta >= 3 for every admissible event; averaging over Z then
gives 3 <= p1 + p2 < 3, a contradiction.

## entry 6 (18:58 UTC) NUMERICAL: the averaging certificate exists with large slack for nu >= 0.2 (lp_probe.py, real case, (PM) assumed)
min p1+p2 (needs < 3) at (nu, kappa^2 = 1 - nu): 2.34 (0.2), 1.96 (0.25), 1.38 (0.33), 1.16 (0.4), 1.05 (0.5), 1.01 (0.7); at kappa^2 = (1-nu)/2:
1.33 (0.25), 1.04 (0.4), 1.01 (0.5). It FAILS (> 4) at nu = 0.1, kappa^2 in {0.45, 0.9} and nu = 0.02, kappa^2 = 0.98. Next: use whichever of Y, Z works, with
kappa_Y^2 <= 4 nu_Z(1-nu_Y-nu_Z)/(1-nu_Y) (C8-KAPPA). Still open: (PM) needs positive overlaps; real case only so far; no rigorous proof yet.

## entry 7 (19:0x UTC) guidance results + PROVED per-event lemmas (robust Lemma 3.54 step c_z <= 1/12)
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
