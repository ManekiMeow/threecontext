# Round 4, direction ALIGNED (sigma_AY = 0 sub-case of the nine-block regime)

Setting throughout: A a 10-event context, Y another context, Z the third; S_A cap S_Y = C psi, nine blocks
(u_j, v_j, kappa_j in (0,1)), no A-sector, sigma_AY = sum_j kappa_j(1-kappa_j) - 2 = 0 (equivalently
sum_j (kappa_j - 1/2)^2 = 1/4).  Theorem 3.53(a) then gives Pi_Z m_j = m_j, Pi_Z p_j = 0.
Notation: lambda_j = sqrt((1-kappa_j)/2), q_j = kappa_j(1-kappa_j)/2 (so sum_j q_j = 1, q_j <= 1/8),
C = sum_j kappa_j u_j u_j^*, K = P - C, C' = sum_j (1-kappa_j)/(2 kappa_j) u_j u_j^*, Q = sum_j q_j u_j u_j^*
= (C - C^2)/2 (all operators on S_A, matrices in the A-basis g_a).

## Log

* [entry 0, 11:16 UTC] Read CONTEXT2-4, exclusions/13 (3.53, 3.56, 3.62), round3/frame/NOTES (entries 1-9),
  round3/dim19/NOTES entries 3-4.  Deadline 12:15 UTC.

* [entry 1] SPLIT PRESERVES ALIGNMENT (PROVED).  Splitting an event of Y or of Z (SPLIT of CONTEXT4: g_u -> a g_u + b e,
  new event -conj(b) g_u + conj(a) e, e a new unit vector orthogonal to everything) does not change S_A, changes S_Y
  (resp. S_Z) only by adding Ce with e orthogonal to S_A, S_Y, S_Z, psi.  So the principal-angle data of (S_A, S_Y)
  minus psi are unchanged except that e joins the Y-sector (resp. nothing changes for (A,Y)); sigma_AY = 0 stays, and
  Pi_Z m_j = m_j, Pi_Z p_j = 0 stay (e is orthogonal to m_j, p_j).  Hence an aligned (A,Y,Z) with sizes (10,y,z)
  gives aligned ones with (10,y+1,z) and (10,y,z+1).  A is never split.  The maximal cases are
  (|A|,|Y|,|Z|) in {(10,10,12), (10,12,10), (10,11,11)}: every aligned configuration of an open partition splits into
  one of them.  Conversely an exclusion valid for all |Y|, |Z| <= 12 (with |Y|+|Z| <= 22) covers everything.

* [entry 2] COORDINATES (re-derivation of the round-3 aligned calculus, frame entries 1, 3; PROVED).
  R := (psi + sum_j T_j)^perp, T_j = span(u_j, v_j) = span(p_j, m_j).  S_A = C psi (+) span(u_j);
  S_Y = C psi (+) span(v_j) (+) Ysec, Ysec subset R; S_Z = C psi (+) span(m_j) (+) Z'', Z'' subset R
  (S_Z perp p_j, contains m_j; Ysec perp A' and perp v_j).  Each T_j reduces Pi_A, Pi_Y, Pi_Z (lines u_j, v_j, m_j;
  <u_j|v_j> = kappa_j, <u_j|m_j> = lambda_j, <v_j|m_j> = -lambda_j), R reduces them with Pi_A = 0 there.
  Events: g_a = s_a psi + sum a_j u_j;  g_y = s_y psi + sum b_j v_j + r_y;  g_z = s_z psi + sum c_j m_j + q_z.
  Lemma 1.1 + normalisation give, for EVERY event x of A, Y or Z with block coefficients x_j:
     (L) 2 c_x = sum_j kappa_j (1 - kappa_j) |x_j|^2   (sector parts do not enter).
  Proof: on T_j, E = (kappa_j - 1/2)(p_j p_j^* - m_j m_j^*), so E^2 = (kappa_j-1/2)^2 there; on R, E = P_Ysec + P_Z'' - 3/2
  and for r in Ysec (resp. Z''), ||E r||^2 = ||(P_Z'' - 1/2) r||^2 = ||r||^2/4.  Then 1 - 9c = sum (2kappa_j-1)^2 |x_j|^2
  + ||sector||^2 and 1 - c = sum |x_j|^2 + ||sector||^2; subtract.
  Operators on S_A: M_Z = Pi_A Pi_Z Pi_A = P + sum lambda_j^2 u_j u_j^* = (I+K)/2;  M_Y = P + C^2 = K^2;
  X := Pi_A Pi_Y Pi_Z Pi_A = P - Q = Pi_A Pi_Z Pi_Y Pi_A (Hermitian);  Q_aa = c_a by (L);  X = M_Z + M_Y/2 - I/2.
  eta_z := Pi_A g_z has coordinates (s_z, lambda_j c_j); theta_z := Pi_A Pi_Y g_z = K eta_z.
  eta_y := Pi_A g_y has coordinates (s_y, kappa_j b_j); theta_y := Pi_A Pi_Z g_y = (P - C') eta_y.
  Triangle-freeness: eta_x in V_N := span{g_a : a in N}, N = N_A(x), and theta_x perp V_N (theta_z is a combination of
  eta_y, y in N_Y(z), supported on A-neighbours of N_Y(z), none of which is in N_A(z)).  Hence (AL1/AL2):
     (N_Z) P_N C eta_z = s_z s_N,  eta_z = s_z C_N^{-1} s_N,  s_N^* C_N^{-1} s_N = 1   (N = N_A(z), s_N = P_N psi);
     (N_Y) P_N C' eta_y = s_y s_N, eta_y = s_y C'_N^{-1} s_N, s_N^* C'_N^{-1} s_N = 1  (N = N_A(y)).
  (C_N, C'_N are positive definite on V_N because ker C = C psi and psi is not in V_N for N != A, all s_a > 0;
  N_A(x) != A for x in Y u Z because the A-neighbourhood mass is < 1, see AL3, or because then eta_x = ... in C psi.)
  Addendum: N_A(x) != A for x in Y u Z: otherwise theta_x perp S_A, i.e. K eta_z = 0 (resp. (P - C') eta_y = 0), but
  K and P - C' are invertible on S_A (eigenvalues 1, -kappa_j, resp. 1, -(1-kappa_j)/(2kappa_j)), so eta_x = 0,
  contradicting <psi|eta_x> = s_x > 0.

* [entry 3] CROSS-DEGREES >= 2 IN EVERY DIRECTION, ANY DIMENSION (PROVED; generalizes dim19 Theorem A1 to the
  sigma_AY = 0 case in any d, for the pairs A-Y and A-Z).
  (a) |N_A(z)| >= 2 for z in Z: N = {a} in (N_Z) gives C_aa = c_a; but Q_aa = c_a means C_aa - (C^2)_aa = 2c_a, so
      (C^2)_aa = -c_a < 0, impossible.
  (b) |N_A(y)| >= 2 for y in Y: N = {a} in (N_Y) gives C'_aa = c_a = Q_aa, but C' - Q = sum_j (1-kappa_j)(1-kappa_j^2)/
      (2 kappa_j) u_j u_j^* is positive definite on psi^perp and g_a is not parallel to psi, so C'_aa > Q_aa.
  (c) |N_Y(a)| >= 2: if N_Y(a) = {y} then Pi_Y g_a = (s_a/s_y) g_y; Pi_Y g_a = s_a psi + sum kappa_j a_j v_j, so r_y = 0,
      b_j = (s_y/s_a) kappa_j a_j and (L) for y and a give sum_j q_j (1 - kappa_j^2)|a_j|^2 = 0, so g_a = s_a psi: impossible.
  (d) |N_Z(a)| >= 2: same with Pi_Z g_a = s_a psi + sum lambda_j a_j m_j: sum_j q_j (1 - lambda_j^2)|a_j|^2 = 0.

* [entry 4] POSITIVITY OF THE 3-PATH MATRIX (PROVED) -- the main new tool.
  General fact (any realization, any three contexts; checked in check1.py on 22 test realizations incl. complex, split,
  degenerate ones, all 6 orders, error <= 7e-16, and on 2-20 "dominated" ordered pairs per realization):
     X_ab := <g_a|Pi_Y Pi_Z|g_b> = sum_{z in N_Z(b) \ N_Z(a)} <g_a|Pi_Y|g_z><g_z|g_b>
                                 = sum_{y in N_Y(a) \ N_Y(b)} <g_a|g_y><g_y|Pi_Z|g_b>,
  because <g_a|Pi_Y|g_z> = sum_y <a|y><y|z> = 0 when a ~ z (no triangle a,y,z), and likewise <g_y|Pi_Z|g_b> = 0 when y ~ b.
  So X_ab = 0 whenever N_Z(b) subset N_Z(a) or N_Y(a) subset N_Y(b).  Also X_aa = 0.
  Aligned case: X = P - Q (entry 2, checked on synthetic aligned subspace configurations to 3e-16, check1.py), Q >= 0,
  Q >= q_min (I - P) with q_min = min_j kappa_j(1-kappa_j)/2 > 0, and Q_aa = c_a.  For a != b put w = s_b g_a - s_a g_b
  (w perp psi, ||w||^2 = c_a + c_b).  Then <w|Q|w> = 2 c_a c_b - 2 s_a s_b Re Q_ab = 2 s_a s_b Re X_ab, hence
     (POS)  Re X_ab >= q_min (c_a + c_b)/(2 s_a s_b) >= q_min > 0   for every pair a != b of A;
            also Re X_ab <= q_max (c_a + c_b)/(2 s_a s_b) <= (c_a + c_b)/(16 s_a s_b).
  Consequences (all PROVED):
  (P1) (Sperner, no repetition) for a != b: N_Z(b) is not contained in N_Z(a), and N_Y(a) is not contained in N_Y(b).
       The ten sets N_Z(a) (subsets of Z) form an antichain of distinct sets; likewise the ten N_Y(a).
  (P2) (no doubly uncovered pair) X = M_Z + M_Y/2 - I/2, so for a != b, (M_Z)_ab + (M_Y)_ab/2 = X_ab != 0: every pair of
       A has a common neighbour in Y or in Z.  [Strengthens frame (U2), which only gave c_a + c_b <= 1/9.]
  (P3) every ordered pair (a,b), a != b, is joined by a path a ~ y ~ z ~ b (y in N_Y(a) \ N_Y(b), z in N_Z(b) \ N_Z(a)),
       and by a path a ~ z' ~ y' ~ b (X = Pi_A Pi_Z Pi_Y Pi_A too).
  Equality structure: isoclinic kappa = 2/3 has q_min = q_max = 1/9 and (POS) is an identity there.

* [entry 5] NEIGHBOURHOODS OF Y- AND Z-EVENTS: SPERNER AND MULTIPLICITY (PROVED).
  (S1) If z, z' in Z and N_A(z) subset N_A(z'), then N_A(z) = N_A(z') and eta_z' = (s_z'/s_z) eta_z.  Same for Y.
       Proof: by (N_Z), eta_z/s_z is the unique minimizer of <w|C|w> on {w in V_N : <psi|w> = 1} (C positive definite
       on V_N), with minimum 1/phi(N) = 1, phi(N) := s_N^* C_N^{-1} s_N.  For N subset N' the minimum over V_N' is <= 1,
       and it equals 1/phi(N') = 1; so eta_z/s_z is also a minimizer over V_N', hence equals eta_z'/s_z'.  Then
       N_A(z') = support of eta_z' in the A-basis (since <g_a|eta_z'> = <g_a|g_z'>) is contained in N.  Y: same with C'.
  (S2) Main parts: zeta_z := (coordinates (s_z, c_j) placed on (psi, u_j)) = M_Z^{-1/2} eta_z form a Parseval frame of
       S_A (Sum_z zeta_z zeta_z^* = I: compress Pi_Z to C psi (+) span m_j); likewise omega_y = K^{-1} eta_y
       (coordinates (s_y, -b_j)), as in frame (AL5).  Events with equal A-neighbourhoods have parallel main parts.
       If k events z_1..z_k share one neighbourhood, g_zi = t_i zeta + q_i with zeta a fixed unit vector, and the Gram
       of the q_i is I - t t^*, of rank >= k - 1, so the Z-sector has dimension >= k - 1.  More precisely: the main
       parts span C^10, so there are >= 10 distinct A-neighbourhoods of Z-events and Sum_N (k_N - 1) <= |Z| - 10.
       Same for Y.  In particular for |Z| = 10 (resp. |Y| = 10) the A-neighbourhoods of Z-events (resp. Y-events) are
       ten distinct sets forming an antichain.
  (S3) Positivity in Y and Z.  On S_Y: X^(Y) := Pi_Y Pi_Z Pi_A Pi_Y = P - Sum_j q_j v_j v_j^* (zero on Ysec);
       on S_Z: X^(Z) := Pi_Z Pi_A Pi_Y Pi_Z = P - Sum_j q_j m_j m_j^* (zero on Z'').  [v_j -> kappa_j u_j -> kappa_j
       lambda_j m_j -> -kappa_j lambda_j^2 v_j; m_j -> -lambda_j v_j -> -lambda_j kappa_j u_j -> -lambda_j^2 kappa_j m_j.]
       Both are Hermitian (so = Pi_Y Pi_A Pi_Z Pi_Y, resp. Pi_Z Pi_Y Pi_A Pi_Z) and Q^(Y)_yy = c_y, Q^(Z)_zz = c_z by (L).
       For x != x' in Y (or Z) with N_A(x) != N_A(x') the vector w = s_x' g_x - s_x g_x' has nonzero main part (else
       eta_x/s_x = eta_x'/s_x', hence equal A-neighbourhoods), so as in entry 4:
          Re X^(Y)_yy' >= q_min ||main(w)||^2 / (2 s_y s_y') > 0,   Re X^(Z)_zz' > 0.
       General 3-path formula (any realization): X^(Y)_yy' = Sum_{z in N_Z(y)\N_Z(y')} <y|z><z|Pi_A|y'>
       = Sum_{a in N_A(y')\N_A(y)} <y|Pi_Z|a><a|y'>; X^(Z)_zz' = Sum_{y in N_Y(z')\N_Y(z)} <z|Pi_A|y><y|z'>.
       Consequences: for y != y' with N_A(y) != N_A(y'): N_Z(y) not subset N_Z(y'); for z != z' with N_A(z) != N_A(z'):
       N_Y(z') not subset N_Y(z).  If |Y| = 10 also: X^(Y) = M^(Y)_Z + M^(Y)_A/2 - I/2 (on psi: 1 = 1 + 1/2 - 1/2; on v_j:
       -q_j = lambda_j^2 + kappa_j^2/2 - 1/2), so every pair of Y-events has a common neighbour in Z or in A.
       (No such linear relation exists for Z: Q^(Z) is quadratic in kappa while M^(Z)_A, M^(Z)_Y are affine.)

* [entry 6] NUMERICAL CHECKS ON GENUINE REALIZATIONS (check2.py).  No aligned nine-block realization is known (the
  point is to exclude them); the closest genuine ones are the S18 boundary instances (kappa_9 = 0, an A-sector q,
  sigma_AY = 0): point-C, point-B, complex point-C, degenerate splits, point split, point-C + B-line split, with A the
  10-context and both choices of Y.  There C := (M_Y - P)^{1/2} (M_Y = P + C^2), Q = (C - C^2)/2 and:
  X = Pi_A Pi_Y Pi_Z Pi_A = P - Q to <= 3e-9 (1e-15 where the square root is well conditioned), Q_aa = c_a to the same
  accuracy, the POS identity <w|Q|w> = 2 s_a s_b Re X_ab to <= 2e-10, Re X_ab >= -4e-17 for all pairs, and exactly one
  pair with X_ab = 0: the twin pair created by the blow-up, for which w lies in ker Q cap psi^perp = C q (the boundary
  degeneracy kappa_9 = 0; with all kappa_j in (0,1), ker Q cap psi^perp = 0 and POS is strict).  Control: in the
  certified (10,11,29) (nine blocks, sigma > 0, not aligned) X != P - Q (error 1e-2), as it must.
  check1.py: general 3-path formula on 22 realizations x 6 orders (<= 7e-16); synthetic aligned subspace configurations
  (random kappa with sum (kappa-1/2)^2 = 1/4, Y-sector 2, Z-sector 1, random A-basis): M_Z = (I+K)/2, M_Y = K^2,
  X = P - Q Hermitian, X = M_Z + M_Y/2 - I/2, Pi_A Pi_Z Pi_Y Pi_A = X, all to 3e-16.

* [entry 7] COMPACT FORMS (PROVED identities) and a heuristic count (NOT a proof).
  (F1) Reflection form of the aligned pair, any |Y|: Phi := [<g_a|R_Z|g_y>] (R_Z = 2 Pi_Z - 1) is a co-isometry
       (Phi Phi^* = I_10: R_Z maps psi -> psi, v_j -> -u_j, and kills nothing of S_A; the Y-sector is sent into R),
       Phi s_Y = s_A, and G_AY := [<a|y>] = K Phi.  Since Phi = 2[<a|Pi_Z|y>] - G_AY with [<a|Pi_Z|y>] supported on
       A-Y non-edges (triangle-freeness), K Phi = -(B_Y o Phi) (B_Y the 0/1 A-Y adjacency, o = Hadamard product):
       the entries of K Phi are 0 on non-edges and equal -Phi on edges.  For |Y| = 10: K = -(B_Y o Phi) Phi^*, and the
       diagonal of this identity is exactly (L) for A (||Pi_Y g_a||^2 = C_aa - c_a = c_a + (C^2)_aa), while
       tr K + tr K^2 = -||G_AY||_F^2 + ||G_AY||_F^2 = 0 is sigma_AY = 0.
  (F2) Cubic form of the A-Z pair, any |Z|: G := G_AZ = [<a|z>] satisfies G G^* = M_Z = (I+K)/2 and K G supported on
       A-Z non-edges, i.e.   G = 2 B_Z o (G G^* G).   (Frobenius product with G gives back sigma_AY = 0.)
  (Heuristic) For |Z| = 10 each Z-event is determined by N_A(z) up to s_z (eta_z = s_z C_N^{-1} s_N); the level-set
       equations (10) and the orthonormality of zeta_z = M_Z^{-1/2} eta_z (45) are 55 real conditions on the data
       (U_A, kappa) (45 + 8 real parameters, real case); the Y-side gives >= 55 more.  The aligned system is therefore
       heavily overdetermined for |Y|, |Z| <= 12 -- but dependent equations occur (as in H33), so this is guidance only.

* [entry 3, addendum] Y-Z cross-degrees >= 2 as well (PROVED, any |Y|, |Z|, d).  If N_Y(z) = {y} then
  Pi_Y g_z = <g_y|g_z> g_y and <psi|.> gives <g_y|g_z> = s_z/s_y, so g_y = (s_y/s_z) Pi_Y g_z; Pi_Y m_j = -lambda_j v_j
  gives b_j = -(s_y/s_z) lambda_j c_j (the sector part of g_y is (s_y/s_z) P_Ysec q_z, irrelevant for (L)); (L) for y and
  for z give sum_j kappa_j(1-kappa_j)(1-lambda_j^2)|c_j|^2 = 0, so all c_j = 0 and 2c_z = 0: impossible.  Symmetrically
  N_Z(y) = {z} gives sum_j kappa_j(1-kappa_j)(1-lambda_j^2)|b_j|^2 = 0.  So all six cross-degrees are >= 2.
  Remark: Theorem 3.53(d) for the pair (Y,Z) applied to an A-event is the identity X_aa + conj = 0, i.e. again (L):
  all per-event identities collapse to (L); the content is in the zero patterns.

* [entry 8] Isoclinic side remark (PROVED, not needed elsewhere): in the isoclinic aligned case (kappa = 2/3, c = 1/10,
  Z-neighbourhoods N with eta_z proportional to s_N, f_N = 2/5) the orthonormality of zeta_z = M_Z^{-1/2} eta_z for two
  Z-events with distinct neighbourhoods N, N' reads f f' + (2/(1-kappa))(<s_N|s_N'> - f f') = 0, i.e.
  |N cap N'|/10 = f f' (1+kappa)/2 = 2/15, |N cap N'| = 4/3: not an integer.  So the isoclinic aligned case with |Z| = 10
  dies at once by integrality (independently of the |Y| >= 45 argument of frame entry 4).

* [entry 9] SELF-CONTAINED FORM OF THE A-Z PAIR FOR |Z| = 10 (PROVED identity; guidance for future work).
  With H := sqrt(2) G_AZ (10 x 10), the triangle-free conditions through Y are equivalent to
     H = B_Z o (H H^* H)      (H and H H^* H agree on the support of H),
  H has singular values sqrt2 (vectors s_A, s_Z, positive) and sqrt(1-kappa_j) (j = 1..9), and (L) for A and Z as well
  as sigma_AY = 0 follow from it (diagonal of K M_Z = X and Frobenius product).  In the isoclinic case H = B/(2 sqrt2)
  with B 4-regular and B B^T = (8/3) I + (4/3) J: non-integral, as in entry 8.  General G: open.

## FINAL REPORT (11:41 UTC)
Proved (all in any dimension, A a 10-event context, (A,Y) nine blocks with sigma_AY = 0, Z third):
 1. SPLIT preserves alignment (Y- or Z-splits); maximal cases (|Y|,|Z|) = (10,12), (12,10), (11,11).       [entry 1]
 2. R3-AL: aligned calculus re-derived: coordinates, (L) 2c_x = sum kappa_j(1-kappa_j)|x_j|^2 for every event,
    M_Z = (I+K)/2, M_Y = K^2, X = P - Q = M_Z + M_Y/2 - I/2, level sets (N_Z), (N_Y).                      [entry 2]
 3. All six cross-degrees >= 2.                                                                             [entry 3]
 4. General 3-path formula (any realization): X_ab = sum over z in N_Z(b)\N_Z(a) = sum over y in N_Y(a)\N_Y(b).
 5. POS: Re X_ab >= q_min (c_a+c_b)/(2 s_a s_b) > 0 for all a != b (q_min = min kappa_j(1-kappa_j)/2).  Hence
    (P1) the N_Z(a) (resp. N_Y(a)), a in A, are ten distinct sets forming an antichain; (P2) every pair of A has a
    common neighbour in Y or Z; (P3) every ordered pair of A is joined by 3-paths through Y,Z and Z,Y.     [entry 4]
 6. Neighbourhoods of Y-/Z-events: inclusion forces equality and parallel eta (S1); >= 10 distinct ones, multiplicity
    excess <= |Z| - 10 (S2); positivity of X^(Y), X^(Z) for events with distinct A-neighbourhoods, Sperner for N_Z(y),
    N_Y(z); covering of Y-pairs when |Y| = 10 (S3).                                                         [entry 5]
 7. Compact forms (F1) K Phi = -(B_Y o Phi), (F2) G = 2 B_Z o (G G^* G); isoclinic + |Z| = 10 non-integral.  [7, 8, 9]
Checks: check1.py (3-path formula on 22 realizations x 6 orders <= 7e-16; synthetic aligned subspace identities
<= 3e-16), check2.py (S18 boundary instances: X = P - Q, Q_aa = c_a, POS identity, Re X >= 0 with the single zero at
the twin pair where w lies in ker Q = C q; control (10,11,29): X != P - Q).
Open: the aligned case itself.  The new constraints (P1)-(P3), (S1)-(S3) are all satisfiable combinatorially (e.g.
circulant incidences); a contradiction must use the metric data (entry 9's equation, or the explicit eta_z = s_z C_N^{-1} s_N
with orthonormal main parts).  No bound on |Y|, |Z| beyond the earlier ones was obtained.

* [entry 10] LORENTZIAN READING (PROVED observation; explains POS).  In the coordinates (psi, u_j) ~ (psi, v_j) ~
  (psi, m_j) of C^10 let L := diag(1, -q_1, ..., -q_9) (trace 0 since sum q_j = 1).  (L) says that the coordinate
  vectors of ALL events (A-events alpha_a, main parts of Y- and Z-events) are L-null with positive time component s_x.
  The Gram of the A-basis for L is X = P - Q; POS is the reverse Cauchy-Schwarz inequality for two future null vectors
  (Re <x|L|y> >= 0, equality iff parallel), made strict by orthonormality: parallel spatial parts would force
  <v|Q|v> = 1 for a unit v perp psi, but Q <= 1/8.  For |Z| = 10 the Z-positivity of entry 5 is the same statement for
  eta_z, which are K-null (K has signature (1,9)): X^(Z)_zz' = <eta_z|K|eta_z'> (X^(Z) = G^* K G).  So an aligned
  configuration is: three (Parseval, with sectors) orthonormal families of future L-null vectors in C^10 whose mutual
  Grams are alpha^* diag(1,kappa) beta (A-Y), alpha^* diag(1,lambda) gamma (A-Z), beta^* diag(1,-lambda) gamma (+ sector
  term) (Y-Z), with triangle-free supports.  Lemma 1.1 and sigma = 0 are built in; the open content is the support
  pattern.

* [entry 11] THEOREM NI: NEAR-ISOCLINIC ALIGNED CONFIGURATIONS ARE EXCLUDED (PROVED; exact-fraction evaluation of the
  explicit criteria in neariso.py).  Notation: kappa_- = min kappa_j, kappa_+ = max kappa_j, q_- = min q_j,
  c_- := q_-/(1+q_-).
  Ingredients (all re-derived here):
   (i)  every a in A has c_a >= c_-  [(L): c_a = sum q_j |a_j|^2 >= q_- (1 - c_a)];
   (ii) every Y-event has f_A(y) <= F_Y := (1-kappa_-)/(1+kappa_-) and every Z-event f_A(z) <= F_Z := kappa_+/(1+kappa_+)
        [C' <= c'_+ (I - P), c'_+ = (1-kappa_-)/(2 kappa_-); on V_N, I - P compresses to I_N - s_N s_N^*, so
        1 = s_N^* C'^{-1}_N s_N >= f/(c'_+(1-f)), f <= c'_+/(1+c'_+); same with C <= kappa_+ (I - P)]   (= R3 frame AL3);
   (iii) cross-degrees >= 2 (entry 3);
   (iv) (= R3 frame U3, re-derived) at a Y-uncovered pair (M_Y)_ab = 0, i.e. (C^2)_ab = -s_a s_b; the matrix
        C^2 - t(I - P) has Frobenius norm^2 sum_j (kappa_j^2 - t)^2 and entry -(1-t) s_a s_b there, so
        sum_{Y-uncovered pairs} c_a c_b <= B_Y := min_{t<1} sum_j (kappa_j^2 - t)^2 / (2(1-t)^2);
        at a Z-uncovered pair C_ab = s_a s_b, entry of C - t(I-P) is (1+t) s_a s_b, so
        sum_{Z-uncovered pairs} c_a c_b <= B_Z := min_{t>-1} sum_j (kappa_j - t)^2 / (2(1+t)^2).
  Statement.  (Y) If F_Y < 3 c_- and (45 - |Y|) c_-^2 > B_Y, there is no aligned configuration.
              (Z) If F_Z < 3 c_- and (45 - |Z|) c_-^2 > B_Z, there is no aligned configuration.
  Proof of (Y): by (i)-(iii), 2 <= |N_A(y)| <= f_A(y)/c_- < 3, so every Y-event has exactly two A-neighbours and covers
  exactly one pair of A; hence at least 45 - |Y| pairs are Y-uncovered and sum_{Y-unc} c_a c_b >= (45 - |Y|) c_-^2 > B_Y,
  contradicting (iv).  (Z) is identical with Z-events.
  Corollary (exact fractions, neariso.py; both criteria are monotone in delta):
   * |Y| <= 12 and all kappa_j in [2/3 - 0.079, 2/3 + 0.079]: excluded  ((Y1) is the binding condition);
   * |Z| <= 12 and all kappa_j in [1/3 - 0.049, 1/3 + 0.049]: excluded.
   (Box bounds used: q_- >= q(2/3 + d) resp. q(1/3 - d); B_Y <= 9 d^2 (4/3 + d)^2 * 81/50 (t = 4/9);
   B_Z <= 9 d^2 * 9/32 (t = 1/3).)  This is a stability version of frame entry 4 (isoclinic: |Y| >= 45).
  NOT covered: the mixed family kappa_j in {1/3, 2/3} (any split): there q_j = 1/9 for all j, hence c = 1/10 for all
  events of A, X_ab = 1/9 for every pair, Y-neighbourhoods have 2..5 and Z-neighbourhoods 3..4 A-events.
  Addendum (extended version, same proof): if every Y-event has <= n A-neighbours (guaranteed when F_Y < (n+1) c_-),
  Y covers <= |Y| C(n,2) pairs, so (45 - |Y| C(n,2)) c_-^2 > B_Y (with 45 - |Y| C(n,2) > 0) is again contradictory;
  likewise for Z.  n = 3, |Y|, |Z| <= 12 leaves >= 9 uncovered pairs.  Exact-fraction scan (neariso.py, monotone in d):
     |Y| <= 12:  all kappa_j in [2/3 - 0.079, 2/3 + 0.079]  excluded (n = 2; n = 3 gives only 0.052);
     |Z| <= 12:  all kappa_j in [1/3 - 0.118, 1/3 + 0.118] = [0.215, 0.451]  excluded (n = 3; n = 2 gives 0.049).
  Since every open-partition aligned configuration has |Y|, |Z| <= 12, both boxes are excluded in all four open
  partitions.

## FINAL REPORT v2 (11:42 UTC; supersedes the v1 summary above, which stays valid)
PROVED (any dimension; A a 10-event context, (A,Y) nine blocks with sigma_AY = 0, Z third; status of each in entries):
 * AL-SPLIT (entry 1): Y-/Z-splits preserve alignment; maximal cases (|Y|,|Z|) in {(10,12),(12,10),(11,11)}.
 * R3-AL-CALC (entry 2): re-derivation of the round-3 aligned calculus incl. (L) for all events.
 * AL-DEG2 (entry 3 + addendum): all six cross-degrees >= 2.
 * GEN-3PATH (entry 4): general 3-path formula; X_ab = 0 under neighbourhood domination (checked on 22 realizations).
 * AL-POS (entry 4): Re X_ab >= q_min (c_a+c_b)/(2 s_a s_b) > 0; (P1) Sperner without repetition for N_Y(a), N_Z(a);
   (P2) every pair of A has a common neighbour in Y or Z; (P3) 3-paths for every ordered pair.  Lorentzian reading
   (entry 10): reverse Cauchy-Schwarz for future null vectors of L = diag(1, -q_j).
 * AL-SPERNER-YZ (entry 5): (S1)-(S3).
 * AL-FORMS (entries 7, 9): K Phi = -(B_Y o Phi); G = 2 B_Z o (G G^* G).
 * AL-NI (entry 11): near-isoclinic exclusion with explicit criteria; boxes |kappa_j - 2/3| <= 0.079 (|Y| <= 12) and
   |kappa_j - 1/3| <= 0.118 (|Z| <= 12) excluded in all open partitions.
 * AL-ISO-INT (entry 8): isoclinic + |Z| = 10 fails by integrality (|N cap N'| = 4/3).
OPEN: the general aligned case; in particular the mixed family kappa_j in {1/3, 2/3} (c = 1/10, X = (10/9)P - I/9) and
configurations near the two excluded boundaries kappa_9 -> 0 (S18) and kappa_9 -> 1 (cap, K2), where q_min -> 0.
