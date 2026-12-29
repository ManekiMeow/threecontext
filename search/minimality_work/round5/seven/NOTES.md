# Round 5, direction SEVEN: the seven-plane rank-one case

START: 2026-12-24 13:35:18 UTC
DEADLINE: 2026-12-24 14:45:18 UTC (70 minutes)

## Log

### entry 1 (13:41 UTC) read CONTEXT2-5, exclusions/13 (3.52-3.72), round4/rank1/NOTES.md, verify:rank1 verdicts,
twoten NT proof. Setting = RK1-7 normal form (notation of round4/rank1 entry 4/6; corrected (S3) signs for Z).

### entry 2 (13:41 UTC) OBSERVATION (to be proved/checked): the pair (B,C) of (10,10,x) satisfies (T2) of Lemma 3.68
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

### entry 7 (16:10 UTC) general form of the row defect (PROVED, general; check_rowid.py) and a remark on d = 19
(GD) In ANY realization, for contexts X != Z:  Pi_X (Pi_Z E + E Pi_Z) Pi_X = Pi_X E^2 Pi_X + Pi_X Pi_Z Pi_X - Pi_X/4 - (3/4) P.
     Proof: Pi_Z E + E Pi_Z = (Pi_Z Pi_X + Pi_X Pi_Z) + (Pi_Z Pi_Y + Pi_Y Pi_Z) - Pi_Z - 3P (expand E, use Pi_Z P = P);
     compress to S_X: the X-terms give Pi_X Pi_Z Pi_X + Pi_X Pi_Z Pi_X, and Pi_X(Pi_Y Pi_Z + Pi_Z Pi_Y)Pi_X =
     Pi_X(E^2 - 1/4 + (9/4)P)Pi_X (Prop 3.72's identity (F-1)(F-2) = E^2 - 1/4 + (9/4)P, compressed to S_X).
     Hence the defect of the general row identity 3c_x(1-3f_Z(x)) = Delta(g_x) + 4 sum_{z notin N_Z(x)} |<g_z|E g_x>|^2 is
       Delta(g) = ||E g||^2 + ||Pi_Z g||^2 - 1/4 - (3/4)|<psi|g>|^2 - 4||Pi_Z E g||^2   (g in S_X).
     (Lemma 3.68 is the case Delta = 0; for (B,C) in the seven-plane case (BC1) gives ||Pi_C g_b||^2 = 1/4 + (3/4)c_b +
     (nu_BC - 1/4)|y_b|^2 and Delta reduces to entry 6's formula.)  Caveat: the row identity itself is equivalent to the
     edge formula (P_N Pi_Y g_x = 0 for N = N_Z(x)); all its content is in Delta.
     Check (check_rowid.py): all 21 test realizations of rlz.py (incl. complex, split, degenerate), 1592 (event, context)
     pairs: row identity 5.1e-15; operator identity (GD) on all ordered context pairs 3.6e-14.
(R19) d = 19 (10,10,10), seven planes: R' = R - N has dimension 2 (RK1-SPLIT), and l_perp, b', c' in R' have the real
     negative triple product -(3/8)alpha^2 (S2).  Rephasing b', c' so that <l_perp|b'>, <b'|c'> > 0 makes <c'|l_perp> < 0,
     and then in a basis (l_perp/|l_perp|, f) of R' (f rephased) all three vectors have REAL coordinates (if
     v = (cos a, sin a), sin a != 0, then <v|c'> real and <c'|l_perp> real force c' real).  So in d = 19 the whole
     subspace configuration (psi, trines, N, R') is real; with the reality constraints (S5), (S10) every event's
     R-component is real up to one phase per event.

### entry 8 (16:11 UTC) frame route to a degree bound (DEAD END, quick)
GF frame of C (rank two when |C| = 10): y_c in C (+) V_C, V_C = span(l, (P_B'-1/2)c'), tr Lambda_{N_C(b)} = |N_C(b)|,
Lambda_N x_b = z_b.  Splitting Lambda_N = z z^*/(x^*z) + Lambda' (Lambda' x = 0, Lambda' <= D - zz^*/(x^*z) on x^perp) leaves
a 2-dim complement, so the bound obtained is |N_C(b)| <= 10 - (6c_b - Delta_b)/(c_b + ||P_{V_C} g_b||^2), about 4 at best;
Theorem 3.60's step-2 trick needs a 1-dim complement (rank one).  Degree <= 4 does not make D_C^B connected
(floor(d^2/4) <= d - 1 fails at d = 4).  So no unconditional degree bound this way.

# FINAL REPORT (direction seven; 16:12 UTC; working time so far about 34 of 70 minutes, pause 13:48-15:55 not counted)
SUMMARY.  Target (exclude rank one with seven planes) NOT reached.  New results, all for (10,10,x) (A the rank-one
10-context, B the other 10-context, C the third), any d:
 * SEV-BC1: the pair (B,C) has a ONE-LINE Gram structure: Pi_B Pi_C Pi_B = P + (Pi_B - P - b'b'^*)/4 + nu_BC b'b'^*,
   nu_BC = ||P_C'b'||^2, i.e. (T2) of Lemma 3.68 holds for (B,C) with l = b'; (B,C) has eight principal cosines 1/2
   (seven common trines + the near-trine block) and a ninth = ||P_C'b'||.  If |C| = 10 also (C,B) has (T2) with l = c'.
 * SEV-BC3: GP8 applies: the graph D_C^B (B-events with disjoint C-neighbourhoods) is DISCONNECTED; for |C| = 10 also
   D_B^C.  So: there is a nonempty S in B, |S| <= 5, such that every b in S and b'' notin S have a common C-neighbour.
 * SEV-DEG (conditional exclusion): the B-C graph has a vertex of degree >= 4; in (10,10,10) the neighbourhood masses
   f_C(b) <= 1/3 (all b in B) and f_B(c) <= 1/3 (all c in C) cannot all hold.  Equivalently: rank one (seven planes) is
   excluded in every (10,10,x) under the extra condition 'all B-C degrees <= 3'.
 * SEV-EDGE, SEV-ROW: exact B-C edge formula and the (B,C) row defect Delta_b = (1-4nu_C)|lam_b|^2 - delta y_b lam_b,
   which is indefinite: this is exactly why Lemma 3.68's 'f <= 1/3' step (and hence an unconditional exclusion) fails.
 * SEV-GD (any realization): Pi_X(Pi_Z E + E Pi_Z)Pi_X = Pi_X E^2 Pi_X + Pi_X Pi_Z Pi_X - Pi_X/4 - (3/4)P, giving the row
   defect in closed form; SEV-R19: in d = 19 (10,10,10) the seven-plane subspace configuration is real.
OPEN: unconditional degree (or mass) bound for B-C; (10,11,11) (no one-line pair there: (Y,Z) has a 2-dim tail form);
 d = 19 (10,10,10) seven-plane case itself.
CLAIMS: SEV-BC1, SEV-BC3, SEV-EDGE, SEV-ROW, SEV-DEG, SEV-GD, SEV-R19 (all PROVED; entries 4, 6, 7).  Builds on verified
 round-4 RK1-7 (incl. (S6)-(S10), fixed signs), GP8, RK1-8, R3-F6 and exclusions/13 Cor 3.56, Cor 3.62, Cor 3.2.
CHECKS: check_bc.py (60 synthetic seven-plane configurations, |C| in {10,11,12}, d = 19 and wider, real and complex;
 all subspace identities <= 7.4e-15); check_rowid.py (21 test realizations, 1592 event-context pairs, <= 5.1e-15; operator
 identity <= 3.6e-14).  Event-level statements (BC3, DEG, reality) have no test instance: no realization with seven planes
 is known (the GP8 algebra itself is verified in round 4).
DEAD ENDS: (1) sign of the (B,C) row formula (Delta_b indefinite: no y^2 term); (2) frame (Lemma 3.59) degree bound for a
 rank-two context: 2-dim complement gives |N| <= ~4, not 3; (3) degree <= 4 does not make D connected; (4) generalized GP8
 for 2-dim forms (pairs (A,B), (B,A), (Y,Z) in (10,11,11)): no contradiction (vectors in R^2 can have positive
 consecutive products and zero weighted sum); (5) the per-event slack identity of (B,C) at A-events is the trace identity
 (rank one); (6) the 'general row identity' itself is equivalent to the edge formula (all content is in Delta);
 (7) the isoclinic sub-case nu_BC = 1/4 is Theorem 3.10 at u = 1/2, which gives no contradiction.
NEXT IDEAS: (a) bound B-C degrees using A: every b with |N_C(b)| >= 4 must satisfy the C-frame positivity with a
 rank-two Omega_C and the A-frame relation Lambda_{N_A(b)}(s_b, phi_b) = (3s_b, lam_b) simultaneously; (b) exploit that
 D_C^B and D_B^C are disconnected AND the Gram identity <g_b|Pi_C|g_b''> = (3/4)s s'' + (nu_BC - 1/4) conj(y_b)y_b'' on
 COVERED pairs (single common neighbour: product of two edge formulas); (c) d = 19: real tail, G_BC = s s^T + kappa y gamma^*
 + W/2 with W a rank-8 partial isometry and prescribed zeros.

### entry 9 (16:13 UTC) precision fixes to the final report
* SEV-BC1(c): the cosine 1/2 has multiplicity AT LEAST eight in (B',C'); exactly eight unless nu_BC = 1/4 (then nine:
  (B,C) is isoclinic at 1/2, Theorem 3.10's u = 1/2 case).  0 < nu_BC < 1: nu_BC = 0 makes b' a B-sector of (B,C) with
  eight blocks (Cor 3.62 applied to the 10-context B forbids it); nu_BC = 1 puts b' in (S_B cap S_C) - psi = 0
  (Cor 3.56(1) with the 10-contexts B, A).
* SEV-DEG uses: every event has a neighbour in each other context (positivity), C has >= 10 events, B has 10.
* Event-level claims (BC3, DEG, reality of conj(y_b)lam_b) are not numerically testable: no realization with seven
  planes is known; their algebra is GP8's (verified round 4) and the subspace identities they rest on are checked.

### entry 10 (16:14 UTC) GENERAL FORM: EIGHT HALF-COSINES => ONE-LINE GRAM => D DISCONNECTED (PROVED)
SEV-HALF8.  In a positive realization (any partition, any d), let B be a 10-event context and C another context with
S_B cap S_C = C psi.  If the compression of Pi_C to B' = S_B - psi has eigenvalue 1/4 with multiplicity >= 8 (eight
principal cosines of (B',C') equal to 1/2), then D_C^B is disconnected; if moreover every B-C degree is <= 3 and
|C| >= 10, there is a contradiction (so such a pair forces a B-C degree >= 4).
Proof.  Pi_B Pi_C Pi_B = P + P_B' Pi_C P_B' (Pi_C psi = psi kills the cross terms).  With W the 1/4-eigenspace (dim 8; if
dim 9 take any 8-dim subspace) and l a unit vector spanning B' - W, P_B' Pi_C P_B' = (1/4)P_W + nu ll^*, which is (T2)
of Lemma 3.68 for (B, C).  GP8 (verified round 4; uses only (T2), positivity, connectivity) gives nu = 1, i.e.
l in (S_B cap S_C) - psi = 0, if D_C^B is connected.  The degree part is SEV-DEG's counting.  QED
In the seven-plane rank-one case of (10,10,x) the hypothesis holds for (B,C) by SEV-BC1 (W = trine B-lines + C y_N,
l = b'), and for (C,B) if |C| = 10.  (In (10,11,11) the seven-plane case gives only seven half-cosines in (A,Y), (A,Z)
(RK1-CHAR fixed) and a two-dimensional complement in (Y,Z): SEV-HALF8 does not apply there.)

# FINAL REPORT ADDENDUM (16:15 UTC; supersedes the claim list above)
CLAIMS (all PROVED): SEV-BC1 (one-line Gram of (B,C), entry 4 + entry 9 fix), SEV-HALF8 (general: eight half-cosines in a
pair with a 10-context => one-line Gram => D disconnected, entry 10), SEV-BC3 (D_C^B disconnected; D_B^C too if |C| = 10),
SEV-EDGE (E on S_B, B-C edge formula), SEV-ROW (closed-form (B,C) row defect; indefinite), SEV-DEG (conditional exclusion:
a B-C degree >= 4; (10,10,10): not all f <= 1/3), SEV-GD (general compressed identity for Pi_Z E + E Pi_Z), SEV-R19
(d = 19 seven-plane configuration real).  Files: NOTES.md, synth_bc.py, check_bc.py, check_rowid.py (this folder).
Status of the target: rank one with seven planes is excluded in all (10,10,x) under the single extra condition
'every B-C degree <= 3' (B the other 10-context); unconditionally open, as are (10,11,11) and d = 19 itself.

### entry 11 (16:16 UTC) SEV-HALF8 in general form (PROVED; same proof)
Let B, C be contexts of a positive realization with |B|, |C| >= 10 and S_B cap S_C = C psi.  If 1/2 is a principal cosine
of (S_B - psi, S_C - psi) of multiplicity >= |B| - 2 (= dim B' - 1), then (T2) holds for (B,C) with a unit l spanning the
rest of B', D_C^B is disconnected (GP8: sum_b s_b <l|g_b> = 0, sum_b |<l|g_b>|^2 = 1 hold for any |B|), and some B-C
degree is >= 4.  Counting for |B| = n >= 10: with all degrees <= 3, s(n-s) <= sum_c (deg_c - 1) <= 3n - |C| <= 3n - 10
< 3(n-3), so s <= 2, and b in S must reach n - s >= 8 > 6 events.
Remark: in the seven-plane case of (10,11,11) the pair (Y,Z) has eight half-cosines (7 trines + (y_N, -z_N)) in the
10-dim Y'; SEV-HALF8 needs nine, i.e. applies in the sub-case where one of the two Y'-Z' cosines is also 1/2.

### entry 12 (16:17 UTC) refinement of SEV-BC3 (PROVED) and stop
D_C^B is exactly the graph of pairs with no common C-neighbour, and by (BC1) such a pair satisfies
(nu_BC - 1/4) conj(y_b) y_b'' = -(3/4) s_b s_b''.  So: nu_BC = 1/4 => every two B-events have a common C-neighbour;
otherwise, with r = y/s and K = 3/(4nu_BC - 1), D_C^B is contained in Z = {conj(r_b) r_b'' = -K}, a disjoint union of complete
bipartite graphs between partner classes {r = rho}, {r = -K/conj(rho)} (and, if K < 0, cliques on classes with |rho|^2 = -K);
events with y_b = 0 are covered with all others.  GP8 = 'D_C^B is not connected'.  Without an upper bound on B-C degrees
these constraints are satisfiable combinatorially (AG(2,3)-type covers), so they cannot close the case alone.
FINAL: the report above (FINAL REPORT + ADDENDUM + entries 9-12) is the final report of this direction.
