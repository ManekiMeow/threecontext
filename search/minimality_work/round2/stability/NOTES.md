# Round 2, direction STABILITY (stability of the ten-event counting)

Target: exclude (10,11,11) and (10,10,12), or sharp partial results, via a robust version of Lemma 3.54.

## Log

* [start] Read CONTEXT2.md, exclusions/13, 01, 02, 06, RESULTS §3. Setting up.

* [step 1] Survey of examples (survey.py, combi.py, uncovered.py):
  - (10,11,29): A has NO rigid event (9c in [0.865,0.937]); pair (A,B) 9 blocks sigma=0.1217, pair (A,C) 9 blocks
    sigma=0.171 (third = B with 11). B leaves 3 A-pairs uncovered ({0,6},{0,8},{6,8}: three A-events with pairwise
    disjoint B-nbhds of size 3); B-degrees in A: 8x3 + 3x4. C (29) covers all 45 pairs, C-degrees 2 or 3.
  - blow-ups (10,12,13): pair (10,12) is "8 trines + A-sector" (sub-case S18), pair (10,13) has k=2.
* [step 2] SUB-CASE S18 (pair (A,Y), |A|=10, k=1, 8 blocks + A-sector q; third context Z): derivations (to verify):
  - sigma=0 forces kappa=1/2 and Pi_Z m_j=m_j, Pi_Z p_j=0, so C^d = C psi + T (8 trines, F=3/2) + R, all Pi block-diag;
    on R: Pi_A=qq^*, Pi_Y=P_Q (Q=Y-sector, dim |Y|-9), Pi_Z=P_Z'' (dim |Z|-9), q perp Q.
  - every event: ||R-part||^2 = 1-9c. t := ||Pi_Z q||^2, r = Pi_Z q, alpha_a=<q|g_a>, theta_y=<r|g_y>, beta_z=<q|g_z>.
  - edge formulas: A-Y: 3 s_a s_y + 2 conj(alpha_a) theta_y ; A-Z: 3 s_a s_z + conj(alpha_a) beta_z ; Y-Z: 3 s s + <rho_y|rho_z>.
  - xi_a = (s_a, alpha_a) is a Parseval frame of C^2; Gamma_N = sum_{a in N} xi_a xi_a^*.
    Y-nbhd N=N_A(y): Gamma_N (3s_y, 2theta_y)^T = (s_y, 0)^T ;  Z-nbhd: Gamma_N (3 s_z, beta_z)^T = (s_z, beta_z)^T.
  - |N_A(y)| = 3 + lambda_y + 4 lambda_y |theta_y|^2/c_y  ;  |N_A(z)| = 3 + lambda_z - |beta_z|^2 (1-lambda_z)/c_z,
    lambda_x = sum_{a in N_A(x)} |alpha_a|^2.
  - M_Y = I/4 + (3/4) s s^T - (1/4) conj(alpha) alpha^T ; M_Z = I/4 + (3/4) s s^T + (t-1/4) conj(alpha) alpha^T.
* [step 3] VERIFIED (s18check.py) on both blow-ups (the only S18 examples, t=1): structure, edge formulas, Parseval frame
  xi, Gamma-equations, |N|-formulas, M_Y/M_Z formulas, ||R-part||^2 = 1-9c: all errors <= 4e-14.
  defects.py: in certified (10,11,29) the spectrum of 4 E Pi_A E is spread (0.24,0.23,0.19,0.09,...): far from the
  rank-one projector of S18. So S18 is a genuinely special (codim>0) sub-case; generic open configurations are far.
* [step 4] S18 consequences (proved, see derivations in final report):
  (E1) A has <=2 rigid  => every y in Y has |N_A(y)| >= 4 (lambda_y>0 since a Y-nbhd has >=3 events, and integrality).
  (E2) A has >=5 deficient => every z in Z has |N_A(z)| <= 3 (|N_A(z)|=4 needs lambda_z=1, i.e. N_A(z) contains all of D).
  (UZ) pairs {a,a'} with no common Z-nbr are exactly xi_a^* H_t xi_a' = 0, H_t = diag(3, -(1-4t)) (Lemma D);
       so |Z| >= (45 - |U_Z|)/3 under (E2). U_Y likewise with H_0 = diag(3,-1).
  (Y-ineq) under (E1): sum_a tan^2(th_a) nu_a >= 1/6, nu_a = sum_{y~a}|theta_y|^2 <= t(1-t),  tan^2 th_a = (1-9c_a)/(9c_a).
  (Z-ineq) under (E2): sum_a tan^2(th_a) (t - nu'_a) >= 1/3, nu'_a = sum_{z~a}|beta_z|^2.
  Uniform A (all c=1/10): U_Z empty for every t<1 => |Z| >= 15: S18 impossible in open partitions for uniform A.
  Single-cover lemma: if {a,b} has exactly one common Z-nbr z then xi_a^*(w_z w_z^* - H_t/4) xi_b = 0, w_z=(3s_z,beta_z);
  three pairwise K-orthogonal vectors in C^2 (K != 0 Hermitian) contain two proportional ones => "xi-twins".
* [step 5] S18 in Bloch/deficiency-vector form (derived, PROVED modulo write-up):
  y_a = (3 s_a, alpha_a) unit in C^2, sum_A y_a y_a^* = diag(9,1). For N subset A: Lambda_N = sum_{a in N} y_a y_a^*.
  Z-nbhd N:  Lambda_N w = diag(3,1) w with w = (s_z, beta_z)  =>  Lambda_N = diag(3,1) - (4-|N|) k k^*, k unit, w perp k.
  Y-nbhd N:  Lambda_N w = diag(3,0) w with w = (s_y, 2 theta_y) =>  Lambda_N = diag(3,0) + (|N|-3) k k^*.
  Hence |N_A(z)| in {2,3} (|N|=1 forces s=0) when |N_A(z)|<=3; lambda_z = |beta_z|^2/(c_z+|beta_z|^2) if |N_A(z)|=3.
  Deficiency vectors d_a := zhat - (Bloch vector of y_a) in R^3: |d_a|^2 = 2 d_{a,z} = 36 delta_a (delta=1/9-c), so
  d_a lies on the Thales sphere S(zhat,1); rigid <=> d_a = 0; sum_A d_a = 2 zhat.
  Z-triangle N: sum_{pairs in N} d_a.d_b = 0  (|D_N|^2 = sum|d|^2, D_N on the Thales sphere, D_N perp D_{A\N}).
  Z-edge {a,b}: d_a.d_b = 2 - 18(delta_a+delta_b)  (so delta_a+delta_b >= 1/18).
  Y-set N (m=|N|>=4): sum_{pairs} d_a.d_b = 18 (m-4) delta(N).
  Uncovered Z-pair (t>1/4): d_a.d_b = -324 T(1-T) c_a c_b, T = 1/(3|1-4t|) = tan th_a tan th_b, opposite phases;
  (t<1/4): d_a.d_b = +324 T(1+T) c_a c_b, equal phases.
  Delta-identity (sum over all pairs of d.d is 0): sum_{P in U_Z} Dl_P = sum_{covered P}(c(P)-1) Dl_P - sum_{Z-edges}(2-18 delta(N)).
  => EXACT COVER (|Z|=11, |U_Z|=12, no pair covered twice, all z triangles) is IMPOSSIBLE (LHS has fixed nonzero sign).
* [step 6] |U_Z| <= 8 when t <= 1/2 (T >= 1/3): each uncovered pair has u_a+u_b >= 2T/(1+T) >= 1/2 (u = 9 delta = sin^2 th),
  two disjoint uncovered pairs exhaust the budget sum u = 1 (only with 4 events u=1/4, rest rigid), and the star K_{1,9}
  needs 8T^2 + G(9T^2-1) <= 0, impossible for T>=1/3. So S18 & t<=1/2 & >=5 deficient => |Z| >= ceil(37/3) = 13;
  with >=6 rigid events Theorem 3.1 gives |Z| >= 12. So S18 with t <= 1/2 => |Z| >= 12.  (PROVED)
* [step 7, after context reset] Re-derived all S18 formulas from the definitions (Lemma 1.1 setup: triangle-free graph,
  non-edges orthogonal). Corrections/precisions:
  - WLOG all events have positive probability (deleting probability-0 events keeps a realization).
  - Uncovered => xi_a^* H_t xi_b = 0 (only this direction is needed; converse not claimed).
  - T >= 1 (t in [1/6,1/3]) => no uncovered pair at all when >= 3 deficient events (u_a+u_b >= 1 for T>=1).
  - K_{1,9} is impossible for every t (balance + sum c = 1 force all leaves rigid).
  - Identities (exact, S18, all events positive):
      sum_y c_y (|N_A(y)| - 4) = 4 sum_a tan^2(th_a) nu_a - 2/3,   nu_a = sum_{y~a} |theta_y|^2,
      sum_z c_z (|N_A(z)| - 3) = 1/3 - sum_a tan^2(th_a) (t - nu'_a), nu'_a = sum_{z~a} |beta_z|^2,
    with sum_y |theta_y|^2 = ||P_Q r||^2 <= t(1-t) and sum_z |beta_z|^2 = t.
  - Remaining S18 range for "|Z| >= 12": t in (1/2,1). Need |U_Z| <= 12 (|Z|=11 needs |U_Z|>=13, since
    |U_Z| = 12 would be an exact cover, excluded by the Delta-identity for t>1/2).
  - Minimal uncovered patterns with >= 13 pairs (blocks K(p,p') between conjugate classes, t>1/4):
    K(2,7), K(3,5), K(4,4), K(2,6)+K(1,1), K(3,4)+K(1,1), K(3,3)+K(2,2).
* [step 8] (P) via budget+balance+(Y-ineq) ALONE FAILS: bnb.py (interval branch-and-bound) excludes K(4,4) for all
  t in (1/2,1), but K(3,5) has relaxed-feasible points with tau >= N(T) near t ~ 0.823 (T=0.1454, w=0.283:
  u=0.204 (x3), u'=0.076 (x5), tau~1.188 > N=1.145), similarly K(2,7) near T~0.134. So need more structure.
* [step 9] KEY NEW TOOL: the Delta-identity WITH SLACK. Let E = #Z-edges (|N_A(z)|=2), X = sum_{covered P}(c(P)-1).
  Slot count: X + 2E = 3|Z| - 45 + |U_Z|. Identity: sum_{P in U_Z} |Dl_P| = -sum_{cov}(c(P)-1) Dl_P + sum_{Z-edges}(2-2u_a-2u_b).
  For t>1/3 (T<1), P in U_Z: |Dl_P| = 4T(1-T)(1-u_a)(1-u_b) (opposite phases, tan tan = T).
  Bounds: |Dl_P| <= |d_a||d_b| = 4 sqrt(u_a u_b); a Z-edge {a,b} has 2-2(u_a+u_b) = Dl <= 2(u_a+u_b) => u_a+u_b >= 1/2,
  so its term is <= 1 (i.e. <= 1/2 per slot).  Hence (Delta-bound):
     4T(1-T) sum_{P in U_Z} (1-u_a)(1-u_b) <= (3|Z| - 45 + |U_Z|) * max(1/2, 4 sqrt(u_(1) u_(2))).
  (u_(1) >= u_(2) the two largest deficits u = 1-9c.)  At the K(3,5) point above: LHS 5.48 > RHS 3*0.816 = 2.45.
* [step 10] SIMPLIFICATION (proved): for ANY two events of A, d_a.d_b >= -1/2 (two points of the Thales sphere
  S(zhat,1): x.y = 2c(c-1) >= -1/2), and w_P = 4T(1-T)v_a v_b <= 4T(1-T)/(1+T)^2 <= 1/2 for P in U* (v = 1-u = 9c,
  (1+a)(1+a') >= (1+T)^2).  Hence every excess slot and every Z-edge slot carries <= 1/2 and
     (Delta*)   sum_{P in U_Z} (1 - 2 w_P) >= 45 - 3|Z|      [S18, all events positive, >=5 deficient, t>1/3].
  Numerics (deltaq3.py, n=11,12): min over all block patterns of the slack is >0 except the full single blocks
  K(p,10-p) at t=1 exactly; and a full single block (no free event) forces T=1/9, i.e. t=1 (D^{-1/2} argument:
  sqrt(p)D^{-1/2}f, sqrt(p')D^{-1/2}f' orthonormal => tan th tan th' = 1/9).
  Plan: rigorous interval B&B of  Phi := sum_{P in U*}(1-2w_P) < 12 (=> |Z|>=12) and < 9 (=> |Z|>=13, with Y-ineq near t=1).
* [step 11] MAIN RESULT (PROVED, analytic; B&B bnb2.py is only a cross-check).
  THEOREM S18. Realization with all events of positive probability. A context with 10 events, Y another context with
  S_A cap S_Y = C psi and A' having a sector (8 blocks + 1-dim A-sector q), Z the third context.
   (a) If A has >= 5 deficient (non-rigid) events then |Z| >= 12.  (With >= 6 rigid events Thm 3.1 gives |Z| >= 12.)
   (b) If A has <= 2 rigid events then |Z| >= 13.
  COROLLARY. In every realization of an open partition (10,10,10),(10,10,11),(10,10,12),(10,11,11) with all events
  positive, every pair (A,Y) with |A|=10 and k=1 has 9 principal-angle blocks and NO A-sector.
  (|Z| <= 12 in all of them; A has <= 2 rigid events: Cor 3.2 / Thm 3.1.)
  Proof outline: t<=1/2: |U_Z|<=8 => |Z|>=13. t in [1/2,1]: Delta* + U_Z subset U* +
     Phi := sum_{U*}(1-2w_P) <= (17|U*| + 64 Delta(U*))/81   [8T(1-T) >= 64/81 on T in [1/9,8/9], v_a v_b >= 1-u_a-u_b,
     sum_a deg(a) u_a <= Delta sum u = Delta],
  and enum_phi.py: max over all disjoint unions of complete bipartite graphs on <= 10 vertices is 805/81 < 10
  (=> 45-3|Z| < 10 => |Z| >= 12); bound >= 9 with |U*| >= 10 only for spanning K(p,10-p), p=2..5, which force t=1
  (D^{-1/2} argument), and t=1 with <=2 rigid events contradicts the Y-identity (theta_y = 0 => sum_y c_y(|N(y)|-4) = -2/3
  => some N(y) = 3 rigid events). So Phi < 9 => |Z| >= 13.
  Cross-check: bnb2.py (interval B&B with budget/balance/Y) resolves Phi<12 (no Y) and Phi<9 (with Y) on T in [1/9,1/3].
* [step 12] Sanity checks: s18check3.py on both blow-ups (S18, t=1): Thales sphere, sum d = 2 zhat, Lambda_N w = D w,
  rank-one K, triangle sums 0, |N|=4 => D_N = 2 zhat, sum_pairs d.d = 0, min d.d >= -1/2: all errors <= 4e-14.
  Strengthening: (b) holds whenever A has >= 5 deficient events: a rigid event is never in a G-orthogonal pair, so a
  spanning block K(p,10-p) needs 0 rigid events, and then t=1 is excluded by the Y-identity.
* [step 13] EXTRA (PROVED, elementary from repo results): if |A| = 10 and dim(S_A cap S_Y) = 2 for some Y, then by
  Thm 3.55(a) hypothesis (H) holds for (A, third) and step 4 of Lemma 3.54 gives >= 8 rigid events in A; Thm 3.1 then
  gives >= 12 events in BOTH other contexts. Hence in (10,10,12) also S_A cap S_B = C psi (Cor 3.2 forbids rigid events),
  so in ALL open partitions every pair with a 10-event context meets only in C psi, and (with Theorem S18) has
  exactly 9 principal-angle blocks and no sector on the 10-event side.
* [step 14] general_frame.py (all examples with a 10-context: point-C, point-B, 10_11_29): y_a = (3s_a, 2Eg_a) unit,
  sum y y^* = 9 (+) Omega, Omega = 4E Pi_A E, tr Omega = 1, Lambda_{N(w)}(s_w,g_w) = (3s_w, 2E Pi_A g_w) for every
  event w outside A, and sum_{pairs} Dl = tr(Omega^2) - 1 (Dl_ab := 2(|y_a^*y_b|^2 - 9c_a - 9c_b + 1)): errors <= 1e-12.
  (10,11,29): sum Dl = tr Omega^2 - 1 = -0.827 (Omega far from rank one).

====================================================================================================================
FINAL REPORT (direction: stability of the ten-event counting)
====================================================================================================================
Conventions: realization with every event of positive probability (WLOG for minimality: deleting probability-0 events
keeps a realization with componentwise smaller contexts); edges = non-orthogonal pairs; s_x = <g_x|psi> > 0, c_x = s_x^2,
u_x := 1 - 9c_x in [0,1) (so 4||E g_x||^2 = u_x by Lemma 1.1; rigid <=> u_x = 0; sum_{a in A} u_a = |A| - 9).
"S18" = pair (A,Y), |A| = 10, S_A cap S_Y = C psi, eight principal-angle blocks and a one-dimensional A-sector C q.

MAIN RESULTS
 [THM S18] (proved) In S18 with third context Z:  |Z| >= 12;  and |Z| >= 13 if A has at least 5 non-rigid events.
 [COR]     (proved) In every realization (all events positive) of (10,10,10), (10,10,11), (10,10,12), (10,11,11):
           every 10-event context A and every other context Y satisfy S_A cap S_Y = C psi, and A' = S_A - psi is
           spanned by the nine A-vectors of nine principal-angle blocks (no A-sector).  New pieces: the S18 case
           (THM S18) and k = 2 in (10,10,12) (via [K2] below).
 [K2]      (proved) If |A| = 10 and dim(S_A cap S_Y) = 2 then A has >= 8 rigid events and both other contexts have
           >= 12 events (Thm 3.55(a) gives (H); step 4 of Lemma 3.54 gives the classes; Thm 3.1 with 3 rigid events).

PROOF OF THM S18 (see steps 2-11 above for the derivations; all identities checked on the blow-ups, the only S18
instances, errors <= 4e-14):
 L1 structure: sigma_AY = 0 forces kappa_j = 1/2, Pi_Z m_j = m_j, Pi_Z p_j = 0; C psi, T = span(p_j,m_j), R reduce all
    three projectors; on R: Pi_A = qq*, Pi_Y = P_Q, Pi_Z = P_Z''; E = 0 on C psi + T. ||P_R g_x||^2 = u_x for all x.
    alpha_a = <q|g_a>, |alpha_a|^2 = u_a, sum s_a alpha_a = 0; r = Pi_Z q, t = ||r||^2; E g_a = alpha_a (r - q/2).
    Edges: <a|y> = 3s_a s_y + 2 conj(alpha_a) theta_y (theta_y = <r|g_y>), <a|z> = 3 s_a s_z + conj(alpha_a) beta_z
    (beta_z = <q|g_z>); sum|theta_y|^2 = ||P_Q r||^2 <= t(1-t).
 L2 y_a = (3s_a, alpha_a) unit, sum y_a y_a^* = diag(9,1); Lambda_N(z)(s_z,beta_z) = (3s_z,beta_z),
    Lambda_N(y)(s_y,2theta_y) = (3s_y,0)  =>  Lambda_N(z) = diag(3,1) - (4-|N|)kk^*, Lambda_N(y) = diag(3,0) + (|N|-3)kk^*;
    |N_A(z)| in {2,3}, or 4 only if N_A(z) contains all non-rigid events; |N_A(y)| >= 3, = 3 only if N_A(y) is 3 rigid.
 L3 Bloch deficiency vectors d_a = zhat - n(y_a): |d_a - zhat| = 1, |d_a|^2 = 4u_a, sum d_a = 2 zhat, sum_{a<b} d_a.d_b = 0,
    d_a.d_b >= -1/2 always; Z-triangle: pair sum 0; Z-edge {a,b}: d_a.d_b = 2-2(u_a+u_b) (=> u_a+u_b >= 1/2).
 L4 a,b uncovered by Z => y_a^* G_t y_b = 0, G_t = diag(1/3, 4t-1) [<a|Pi_Z|b> = (1/4) y_a^* G_t y_b].  t > 1/4: opposite
    phases, tan th_a tan th_b = T = 1/(3(4t-1)), d_a.d_b = -w_ab, w_ab = 4T(1-T)(1-u_a)(1-u_b) in (0,1/2]; the set U* of
    G_t-orthogonal pairs is a disjoint union of complete bipartite graphs between classes of equal y_a; rigid events
    are in no such pair.
 L5 sum_y c_y(|N_A(y)|-4) = 4 sum_a tan^2(th_a) nu_a - 2/3 (nu_a = sum_{y~a}|theta_y|^2). If t = 1 then theta = 0 and some
    N_A(y) consists of three rigid events.
 L6 (>=5 non-rigid, t <= 1/2) uncovered pairs have u_a+u_b >= 2T'/(1+T') >= 1/2 (T' = 1/(3|1-4t|) >= 1/3; none if T'>=1 or
    t = 1/4), so no two disjoint ones; stars K_{1,9} violate sum s_a alpha_a = 0; hence |U_Z| <= 8 and 3|Z| >= 37.
 L7 (Delta*) (>=5 non-rigid, t > 1/3): summing the per-z pair identities of L3 against sum_{pairs} d.d = 0 gives
    sum_{U_Z} w_P = -sum_{cov}(c(P)-1) d.d + sum_{Z-edges}(2-2u_a-2u_b) <= X/2 + E, X + 2E = 3|Z| - 45 + |U_Z|, hence
    sum_{P in U_Z} (1 - 2 w_P) >= 45 - 3|Z|.
 L8 (t in [1/2,1], T in [1/9,1/3]) Phi := sum_{U*}(1-2w_P) <= (17|U*| + 64 Delta(U*))/81 (8T(1-T) >= 64/81,
    (1-u_a)(1-u_b) >= 1-u_a-u_b, sum deg*u <= Delta).  Enumeration (enum_phi.py): max = 805/81 < 10; >= 9 with |U*| >= 10
    only for spanning K(p,10-p), p = 2..5; spanning single block (no free event) forces T = 1/9 (sqrt(p)D^{-1/2}f and
    sqrt(10-p)D^{-1/2}f' orthonormal => tan tan = 1/9) and needs 0 rigid events; with 0 rigid events t = 1 is excluded by L5.
 Conclusion: >=5 non-rigid: t<=1/2 => |Z|>=13 (L6); t>=1/2 => 45-3|Z| <= Phi < 9 => |Z| >= 13.  >=6 rigid: Thm 3.1 => |Z|>=12.
 COR: A has <= 2 rigid events in all open partitions (Cor 3.2, Thm 3.1); third contexts have <= 12 events; k = 2 is
 excluded by [K2] (another context has <= 11 events, or in (10,10,12) the other 10-context).

OTHER CLAIMS
 [GF] (proved, checked) For any 10-event context A: y_a = (3s_a, 2E g_a) are unit vectors in C + C^d with
      sum y_a y_a^* = 9 (+) Omega, Omega = 4E Pi_A E, tr Omega = 1; for every event w outside A,
      Lambda_{N_A(w)} (s_w, g_w) = (3 s_w, 2 E Pi_A g_w); and sum_{a<b} 2(|y_a^* y_b|^2 - 9c_a - 9c_b + 1) = tr Omega^2 - 1 <= 0,
      with equality iff Omega has rank one (true in S18). general_frame.py: errors <= 1e-12 on point-C, point-B, 10_11_29.
 [REF] (refuted) "Budget, balance and the Y-inequality alone exclude >= 13 uncovered Z-pairs in S18 for t in (1/2,1)":
      K(3,5) with u = 0.204 (x3), u' = 0.0762 (x5), two free events u = 0.0035, T = 0.1454 (t = 0.823) satisfies all three
      (tau = 1.188 > N = 1.145).  The Delta-identity (L7) is what excludes it (Phi = 4.04 < 9).
 [t=1] (proved) In S18, t = 1 forces >= 3 rigid events in A (direct: theta = 0 => m_A(y) = 1/3, |N(y)| = 3 + lambda_y,
      sum_y c_y lambda_y = 1/3).

DEAD ENDS
 * Perturbation in sigma alone: 9-block sigma = 0 is a 9-parameter family (sum (kappa_j - 1/2)^2 = 1/4) far from the trine
   normal form; edge-formula error budget is of the size of the main term.
 * Inside S18 the slack identities of the (A,Z) and (Y,Z) pairs are automatically satisfied.
 * Plain covering count |Z| >= (45 - |U_Z|)/3 plus budget/balance/Y-inequality: not enough for t in (1/2,1) ([REF]).
 * Global sums sum c|N| reproduce known identities.
 * Generic open configurations are far from S18: in (10,11,29) Omega has spectrum (0.24,0.23,0.19,0.09,...).

NEXT IDEAS
 1. 9-block case via [GF]: find per-neighbourhood "pair-sum" identities with controlled slack (in S18 they are exact
    because Lambda_N - D is rank one in C^2).  In the 9-block sigma = 0 (aligned) family the data are explicit (derived,
    unchecked: no example): frame diag(9,(2kappa_j-1)^2), Z-equation Lambda_N w = diag(3, 1-2kappa_j) w,
    Y-equation Lambda_N w = diag(3, kappa_j(2kappa_j-1)) w; S18 is its boundary kappa_9 -> 0.
 2. Rank-one Omega with 9 blocks (if it exists) reduces to a 2D problem with a non-diagonal right-hand side.
 3. (10,11,11): the 11-contexts now have a 1-dim sector relative to A (B' = span(v_j) + C q_B); analyse that side.
 4. Feed the new structure (all 10-pairs have 9 blocks, no A-sector; in (10,10,x) S_A + S_B is 19-dim with no sectors)
    into the dimension-19/20 arguments.
====================================================================================================================
* [step 15] final_check.py on all seven examples: the S18 pairs (blow-ups, 8 rigid) have |Z| = 13; the k = 2 pairs
  (blow-ups) have 8 rigid events and other contexts 12, 13 ([K2] consistent); in 10_11_29 (A: 0 rigid) both pairs of A
  have k = 1, nine blocks, no A-sector (as THM S18 requires for the pair whose third context has 11 events).
  H33, B-C, 11_11_16, 11_11_14 have no 10-event context (hypotheses void).  No statement fails on any example.
