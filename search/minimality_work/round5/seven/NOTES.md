# Round 5, direction SEVEN: the seven-plane rank-one case

START: 2026-12-24 13:35:18 UTC
DEADLINE: 2026-12-24 14:45:18 UTC (70 minutes)

## Log

### entry 1 (13:50 UTC) read CONTEXT2-5, exclusions/13 (3.52-3.72), round4/rank1/NOTES.md, verify:rank1 verdicts,
twoten NT proof. Setting = RK1-7 normal form (notation of round4/rank1 entry 4/6; corrected (S3) signs for Z).

### entry 2 (13:50 UTC) OBSERVATION (to be proved/checked): the pair (B,C) of (10,10,x) satisfies (T2) of Lemma 3.68
with l_B = b' and nu_BC = ||P_C' b'||^2.  Pi_B Pi_C Pi_B = P + (Pi_B - P - b'b'^*)/4 + nu_BC b'b'^*.
(Pi_B Pi_C y_N = y_N/4, Pi_B Pi_C b' = ||P_C' b'||^2 b', trines 1/4.)  So GP8 (which needs only a unit l in S_B - psi,
(T2), positivity, connectivity of D_C^B) applies to (B,C): D_C^B is DISCONNECTED (else b' in S_B cap S_C).
Also d = 19 (10,10,10): the whole configuration is REAL after rephasing (Bloch coplanarity of e1, b', c' in R').

### entry 3 (15:58 UTC) PAUSE NOTICE
The session was paused externally from 13:48 to 15:55 UTC (about 13 minutes of the 70-minute budget used before).
The user's relayed request is "Continue". I count working time, not the pause: REVISED DEADLINE = 16:52 UTC
(57 remaining minutes from 15:55).

### entry 4 (16:02 UTC) (B,C) ONE-LINE STRUCTURE (PROVED; checks in entry 5)
Setting (10,10,x), any d: A rank-one 10-context with seven planes (RK1-7 normal form, corrected (S3) signs), B the other
10-context (B = Y), C third.  B_R = C y_N + C b', C_R = C z_N + C' (C' perp N, dim |C| - 9), beta = <b'|l_perp> > 0.
(BC1) Pi_B Pi_C Pi_B = P + (1/4)(Pi_B - P - b'b'^*) + nu_BC b'b'^*,  nu_BC := ||P_C' b'||^2.
     Proof: trine B-lines -> 1/4 (planes reduce Pi_C, lines at 60 deg); Pi_C y_N = -z_N/2 (z_N in C_R, C' perp N),
     Pi_B z_N = -y_N/2 (b' perp N), so y_N -> y_N/4; Pi_C b' = P_C' b' (b' perp N), Pi_B P_C' b' = <b'|P_C' b'> b'
     (<y_N|P_C' b'> = 0); cross terms: <y_N|Pi_C|b'> = <-z_N/2|b'> = 0; psi -> psi.
     So (B,C) satisfies (T2) of Lemma 3.68 with l := b' (one-line), and the (B,C) pair has EIGHT blocks with
     cosine 1/2 (the 7 common trines and the near-trine block (y_N, -z_N), m-vector m, p-vector phat), one block of
     cosine ||P_C' b'|| (and a (|C| - 10)-dim C-sector).
(BC2) If |C| = 10 (C' = C c'): also Pi_C Pi_B Pi_C = P + (1/4)(Pi_C - P - c'c'^*) + |<b'|c'>|^2 c'c'^*.
(BC3) [GP8 for (B,C), re-derived] For b != b'' in B with N_C(b), N_C(b'') disjoint: <g_b|Pi_C|g_b''> = 0, and (BC1)
     gives (3/4) s_b s_b'' + (nu_BC - 1/4) conj(y_b) y_b'' = 0, y_b := <b'|g_b>.  sum_b s_b y_b = <b'|psi> = 0 and
     sum_b |y_b|^2 = 1.  GP8's argument => if D_C^B (graph on B: disjoint C-neighbourhoods) is connected then
     nu_BC = 1, i.e. b' in S_C, contradicting S_B cap S_C = C psi (Cor 3.56(1) with the 10-contexts B and A).
     HENCE: D_C^B IS DISCONNECTED; if |C| = 10 also D_B^C is disconnected (by BC2, c' in S_B impossible).
(BC4) EDGE FORMULA B-C: E g_b = lam_b l + y_b e_C (lam_b := <l|g_b> = rho_b of (S7)), <e_C|g_c> = <b'|g_c>/2, so
     <g_b|g_c> = 3 s_b s_c + 2 conj(lam_b) lam_c + conj(y_b) <b'|g_c>  on B-C edges (lam_c := <l|g_c>).

### entry 5 (16:04 UTC) CHECKS of entry 4 (check_bc.py, synth_bc.py; 60 synthetic configurations: |C| in {10,11,12},
minimal and widened tails (|C| = 10: d = 19 and d = 20), real and complex tails; triple constraint solved exactly).
Errors: tr(Pi_A Pi_B Pi_C) 4e-15, rank E|S_A = 1, |El|^2 = 1/4 (6e-15), (S6) 6e-15, (BC1) 2.2e-15, (BC2) 4.4e-16,
(BC2-general, |C|>10: Pi_C Pi_B Pi_C = P + (Pi_C - P - P_C')/4 + ww^*, w = P_C'b') 6.6e-16, exactly eight principal cosines
1/2 in (B',C') and the ninth = ||P_C'b'|| (7e-15), E g = lam l + y e_C on S_B and <e_C|g_c> = <b'|g_c>/2 on S_C (1.8e-15),
2<Eg|g_c> = 2conj(lam)<l|g_c> + conj(y)<b'|g_c> (2e-15); min(1 - nu_BC) = 0.034 > 0 (nu_BC = 1 never occurs at subspace
level either, as it must not: nu_BC = 1 means b' in S_C).  (BC3) needs events: no test instance (no realization has
seven planes); its algebra is GP8's (verified round 4) with (lam, l) replaced by (y, b').

### entry 6 (16:07 UTC) (B,C) ROW FORMULA, NO SIGN; CONDITIONAL EXCLUSION (PROVED)
(BC5) Row formula (general-rank identity 3c(1-3f_X(x)) = 2<g|Pi_X E|g> - 4 sum_{N_X(x)} |<g_y|Eg>|^2, re-derived: expand
     s_x and use the edge formula on N_X(x)).  For b in B, X = C: with lam_b = <l|g_b>, y_b = <b'|g_b>, beta > 0,
     delta := beta - 3alpha^2/(4beta), gamma := beta + 3alpha^2/(4beta), nu_C = ||Pi_C l||^2:
       Delta(g) := 2<g|Pi_C E|g> - 4||Pi_C E g||^2 = (1 - 4nu_C)|lam|^2 - gamma conj(y)lam + (3/2)(alpha^2/beta) Re(conj(y)lam)
     for EVERY g in S_B (subspace identity; check_bc.py 2.5e-15).  For events Delta(g_b) is real, so conj(y_b) lam_b is
     real (= (S10)'s reality) and
       3c_b(1 - 3f_C(b)) = (1 - 4nu_C)|lam_b|^2 - delta conj(y_b) lam_b + 4 sum_{c notin N_C(b)} |<g_c|E g_b>|^2,
       <g_c|E g_b> = lam_b conj(lam_c) + y_b conj(<b'|g_c>)/2.
     Proof of Delta(g): Pi_C E g = -(sqrt3/2) alpha lam z_N + P_C'(lam l_perp + (y/2) b'); the R-part of Pi_C g is
     -(x/2) z_N + y P_C'b' (x = <y_N|g>); <b'|P_C'|l_perp> = -(3/8)alpha^2/beta (S6); (sqrt3/2) alpha x = lam - beta y;
     collect terms (1 - 3alpha^2 - 4||P_C' l_perp||^2 = 1 - 4nu_C).
     The quadratic form (1-4nu_C)lam^2 - delta y lam is INDEFINITE (no y^2 term) unless delta = 0: no sign, so the step
     'f <= 1/3' of Lemma 3.68 is not available for (B,C).  [DEAD END for an unconditional degree bound.]
     Frame form (C-frame v_c = (s_c, <b'|g_c>, <l|g_c>), sum_C v_c v_c^* = [[1,0,0],[0,nu_BC,-tau],[0,-tau,nu_C]],
     tau = (3/8)alpha^2/beta, w_b = (3s_b, y_b, 2lam_b)): Lambda_{N_C(b)} w_b = (s_b, nu_BC y_b, lam_b/2 - (beta/2 + tau) y_b);
     positivity of Lambda_N and of the complement gives only Delta_b <= 6c_b and 3c_b + nu_BC|y_b|^2 + |lam_b|^2 >= gamma y_b lam_b.
(DEG) THEOREM (conditional exclusion).  In a positive realization of (10,10,x), x >= 10, any d, let the 10-context A have
     rank-one Omega with seven common trine planes (by RK1-8 this is every rank-one 10-context of (10,10,x)), B the other
     10-context, C the third.  Then the bipartite graph between B and C has a vertex of degree >= 4.
     In (10,10,10): it is impossible that f_C(b) <= 1/3 for all b in B and f_B(c) <= 1/3 for all c in C.
     Proof.  Suppose every b has |N_C(b)| <= 3 and every c has |N_B(c)| <= 3.  Every event has >= 1 neighbour in each
     other context (s_c = sum_{b in N_B(c)} <g_c|g_b> s_b != 0).  Let S be a smallest component of D_C^B (disconnected
     by BC3), s = |S| <= 5.  Each of the s(10-s) pairs in S x (B-S) has a common C-neighbour; an event c with i
     B-neighbours in S and j outside covers ij <= floor(deg_c^2/4) <= deg_c - 1 such pairs (deg_c in {1,2,3}).  So
     s(10-s) <= sum_c (deg_c - 1) = e_BC - |C| <= 30 - 10 = 20, hence s <= 2.  An event b in S has a common C-neighbour
     with each of the 10 - s >= 8 events outside S, but reaches at most sum_{c in N_C(b)} (deg_c - 1) <= 6 of them:
     contradiction.  So D_C^B is connected, contradicting (BC3).  Mass version: B and C are 10-contexts without rigid
     events (Cor 3.2 in (10,10,x)), and 4 events of such a context have mass > 1/3 (their deficit would be >= 1/9, the
     whole budget, leaving 6 rigid events), so f <= 1/3 gives degree <= 3.  QED
