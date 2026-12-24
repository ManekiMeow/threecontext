# connect8 NOTES (round 6): eight planes in (10,11,11), connectivity of D_Y / D_Z

START: 2026-12-24 17:51 UTC
DEADLINE: 2026-12-24 19:01 UTC (70 min working time)

## Log
- 17:51 started; reading CONTEXT2-6, exclusions/13 (3.52-3.83), round5 eightplanes.
- 17:58 read CONTEXT2-6, exclusions/13 (3.53-3.54, 3.56, 3.68-3.70, 3.73-3.76, 3.82-3.83), round5 eightplanes NOTES and
  VERDICTS. Setting "H8": positive (10,11,11) realization, eight common trine planes, A the 10-context, notation of
  Theorem 3.76(b) and EP-TAIL. Theorem 3.1 + Corollary 3.2: A has <= 2 rigid events, Y and Z have none.

## entry 1 (18:05 UTC) metric structure of D_X (PROVED; checks in entry 2)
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
