# Round 4 referee: direction ALIGNED (verify round4/aligned claims)

Referee started 11:45 UTC, deadline 13:40 UTC. Read CONTEXT2-4, exclusions/13 (3.53), round3/frame/NOTES,
round4/aligned/NOTES (entries 0-11, final report v2). Verdicts appended below as reached.

## Verdicts

### AL-SPLIT -- CORRECT  (11:51 UTC)
Re-derived. SPLIT of u in X: g_u -> a g_u + b e, new -conj(b) g_u + conj(a) e (e a new unit vector orthogonal to
everything); the two new vectors are orthonormal with span = span(g_u, e), overlaps with other contexts are a-bar and
-b times the old ones (same neighbourhoods, a, b != 0), so triangle-freeness, orthonormality, psi in each span and
positive probabilities persist; S_X -> S_X (+) Ce, the other S_k unchanged.
X = Y: for x in A' cap (Y' (+) Ce), x = y + t e with <e|x> = t = 0, so cap stays 0; A' cap (Y'(+)Ce)^perp = A' cap Y'^perp = 0
(no A-sector); P_A' P_Y'' P_A' = P_A' P_Y' P_A' since P_A' e = 0, so the kappa_j, u_j and v_j = P_Y'' u_j / kappa_j are
unchanged; e joins the Y-sector; sigma_AY unchanged = 0.  X = Z: (S_A, S_Y) untouched; Theorem 3.53(a) applied to the
new realization (or directly: e perp m_j, p_j) gives Pi_Z' m_j = m_j, Pi_Z' p_j = 0.  Size bookkeeping: (10,10) ->
(10,12)/(12,10)/(11,11); (10,11) -> (10,12)/(11,11); (11,10) -> (12,10)/(11,11); (10,12), (12,10), (11,11) already
maximal; all three are open partitions ((10,10,12) twice, (10,11,11)).  Nothing numerical to check beyond SPLIT itself
(verified in round 3; v_gen3path.py also runs on rlz.py's split realizations).

### GEN-3PATH -- CORRECT  (11:51 UTC)
Re-derived (pure triangle-freeness: <a|Pi_Y|z> = sum_y <a|y><y|z> = 0 for z ~ a; <y|Pi_Z|b> = 0 for y ~ b).  Independent
check v_gen3path.py: on all 21 realizations of rlz.py (the attack's "22" is a miscount: 7 base + 10 extra + 4 split),
all 6 context orders, BOTH expansions (the attack's check1.py tests only the Z-expansion): errors <= 6.2e-16; X_aa <= 7e-16;
dominated ordered pairs (N_Z(b) <= N_Z(a): 0-20 per realization, and N_Y(a) <= N_Y(b): same counts) all have |X_ab| <= 2e-16.
Also checked combinatorially that every 3-path a~y~z~b has y notin N_Y(b), z notin N_Z(a) (0 violations), as used in
AL-POS (P3).

### R3-AL-CALC -- CORRECT  (11:55 UTC)
Every step re-derived. (a) Thm 3.53(a) at sigma = 0: all left-hand terms are >= 0 and kappa_j(1 -+ kappa_j) > 0, so
Pi_Z m_j = m_j, Pi_Z p_j = 0; Halmos decomposition with zero cap and zero A-sector gives A' = span u_j, Y' = span v_j (+)
Ysec with Ysec perp generic part, Z'' perp psi, m_j (by definition) and p_j (S_Z perp p_j), so Ysec, Z'' lie in R.
(b) On T_j: uu*+vv* = (1+k)pp* + (1-k)mm*, E = (k-1/2)(pp* - mm*); on R: E r = (P_Z'' - 1/2) r for r in Ysec, (P_Ysec - 1/2) r
for r in Z'', norm^2 = |r|^2/4 since (P-1/2)^2 = 1/4; E-images of the block part and the sector part lie in sum T_j and R
(orthogonal); Lemma 1.1 + normalisation give 8c = sum (1-(2k-1)^2)|x_j|^2.  (c) u -> lam m -> -lam^2 v -> -lam^2 k u in both
orders; M_Z = P + sum lam^2 uu* = (I+K)/2, M_Y = P + C^2 = K^2 (PC = 0); X = P - Q = (K+K^2)/2.  (d) theta_z is a combination
of eta_y (y in N_Y(z)) supported on A-neighbours of N_Y(z), disjoint from N_A(z) by triangle-freeness; theta_z = K eta_z
in coordinates; C_N > 0 because ker C = C psi and psi notin V_N (all s_a > 0, N != A); N != A because K (eigenvalues 1,
-kappa_j) and P - C' (1, -(1-k)/(2k)) are invertible.  Y-part identical with theta_y = (P - C') eta_y (Pi_A Pi_Z kills r_y).
Numerics (mine): v_synth.py (48 synthetic aligned subspace configurations, complex random ONBs, sectors (ys,zs) in
{(0,0),(0,2),(2,0),(1,1),(2,2),(0,1)}): E-norm identity 4|Eg|^2 = sum (2k-1)^2|x_j|^2 + |sector|^2 for every basis vector of
S_A, S_Y, S_Z (1e-15), M_Z, M_Y, X = P - Q in both orders, theta_z = K eta_z, theta_y = (P - C') eta_y (all <= 6e-16).
v_s18.py on the GENUINE boundary realizations (rlz.py: point-C, point-B, complex point-C, degenerate splits, point split,
point-C + B-line split; A = the 10-context, both choices of Y): these are aligned with kappa_9 = 0 (S18, A-sector q,
t = |Pi_Z q|^2 in {0, 1}) or kappa_9 = 1 (cap, K2 boundary) -- (L) holds for EVERY event of A, Y and Z (<= 2e-15),
X = P - Q and Q_aa = c_a (<= 1e-15), theta_z = K eta_z and P_N C eta_z = s_z s_N for every Z-event (<= 1e-15), theta_y =
(P - C') eta_y on the kappa > 0 part with no q-component (<= 2e-15).  Control: the certified (10,11,29) (sigma = 0.12, 0.17)
violates (L), X = P - Q, theta_z = K eta_z by 1e-2 .. 5e-2, as it must.

### AL-DEG2 -- CORRECT  (11:55 UTC)
Re-derived all six cases.  (i) N_A(z) = {a}: (N_Z) gives C_aa = c_a, and diag(C - C^2) = 2c gives (C^2)_aa = |C g_a|^2 = -c_a.
(ii) C' - Q = sum (1-k)(1-k^2)/(2k) uu* > 0 on psi^perp (v_synth: smallest eigenvalue >= 0.033 on psi^perp in all runs).
(iii)-(vi): Pi_X g = <g_x|g> g_x and <psi|.> give <g_x|g> = s_g/s_x, so g_x = (s_x/s_g) Pi_X g; block maps Pi_Y u = k v,
Pi_Z u = lam m, Pi_Y m = -lam v, Pi_Z v = -lam m; comparing (L) for the two events gives sum k(1-k)(1-k^2)|a_j|^2 = 0 resp.
sum k(1-k)(1-lam^2)|.|^2 = 0 (1 - lam^2 = (1+k)/2 > 0), hence g = s psi (c = 1 > 1/9) or c = 0.  Degree 0 is excluded
trivially (psi in every context span, s_x > 0); the proof only treats degree 1, which is all that is needed.

### AL-POS -- CORRECT  (11:55 UTC)
Re-derived: w = s_b g_a - s_a g_b is in S_A, perp psi, |w|^2 = c_a + c_b; <w|Q|w> = c_b Q_aa + c_a Q_bb - 2 s_a s_b Re Q_ab
= 2 c_a c_b - 2 s_a s_b Re Q_ab = 2 s_a s_b Re X_ab (X_ab = s_a s_b - Q_ab); q_min (I-P) <= Q <= q_max (I-P) on S_A.
(P1) from GEN-3PATH (both kinds of domination give X_ab = 0; applied to both orders of every pair: no equality, no
containment); (P2) from X = M_Z + M_Y/2 - I/2 (off-diagonal entries of M_Z, M_Y vanish without a common neighbour);
(P3) X_ab != 0 gives a non-zero term <a|y><y|z><z|b>; triangle-freeness automatically gives y notin N_Y(b), z notin
N_Z(a) (checked combinatorially in v_gen3path.py), and X Hermitian gives the Z-then-Y path.  Lorentzian remark checked:
two orthogonal L-null vectors with parallel spatial parts s psi + x v, s' psi + y v force <v|Q|v> = 1 > 1/8 (correct).
Numerics: POS identity on the genuine boundary realizations (v_s18.py) <= 1.3e-16; min Re X_ab >= -4e-17 (the zero pair is
the twin pair, w in ker Q = C q there).  No counterexample possible in the interior: the inequality is a two-line identity.

### AL-SPERNER-YZ -- CORRECT  (11:56 UTC)
(S1) Re-derived: on V_N (C_N > 0, N != A) the strictly convex problem min <w|C|w>, <s_N|w> = 1 has the unique minimizer
C_N^{-1}s_N/phi(N) = eta_z/s_z with value 1/phi(N) = 1; for N <= N' the minimum over V_N' is <= 1 and equals 1/phi(N') = 1,
so eta_z/s_z = eta_z'/s_z' and supp eta_z' = N_A(z') (since <g_a|eta_z'> = <g_a|g_z'>) is contained in N.  Y: same with C'.
(S2) J: psi -> psi, u_j -> m_j is an isometry onto C psi (+) span m_j subset S_Z, so sum_z (J*g_z)(J*g_z)* = J* Pi_Z J = I_10,
and J*g_z = (s_z, c_j) = M_Z^{-1/2} eta_z; grouping by A-neighbourhood gives >= 10 groups; Gram(q_i) = I - t t* has rank >= k-1.
Y: J': psi -> psi, u_j -> -v_j, omega_y = (s_y, -b_j) = K^{-1} eta_y.  (S3) block maps give X^(Y) = P - sum q v v*, X^(Z) =
P - sum q m m* (sectors killed since Pi_A R = 0); w = s_x' g_x - s_x g_x' has main part 0 iff eta_x/s_x = eta_x'/s_x'
iff equal A-neighbourhoods (supports); 3-path expansions by triangle-freeness; for |Y| = 10 (Ysec = 0) X^(Y) = M^(Y)_Z +
M^(Y)_A/2 - I/2 (psi: 1; v_j: lam^2 + k^2/2 - 1/2 = -q_j) -- correctly restricted to |Y| = 10, since on Ysec the right side
is P_Ysec P_Z'' P_Ysec - 1/2, not 0.  Numerics (v_synth.py, all sector shapes): X^(Y), X^(Z) operator formulas <= 2e-16,
the |Y| = 10 linear relation <= 3e-16, Parseval of zeta and omega <= 4e-15, zeta/omega = main-coordinate maps <= 1.3e-15.
Boundary realizations (v_boundary.py): in the cap instances (kappa_9 = 1, C still > 0 on psi^perp) every Z-neighbourhood
has C_N > 0 and phi(N) = 1 (<= 6e-15) and there is NO strict containment N_A(z) < N_A(z'), as (S1) predicts; the only
strict containments found are in the degenerate realizations with kappa_9 = 0 and a probability-0 event, where C_N is
singular (min eigenvalue ~1e-16), i.e. outside the hypotheses.  Note: the summary's "no-containment property for N_Z(y)
and N_Y(z)" needs the qualifier N_A(y) != N_A(y') (resp. N_A(z) != N_A(z')), which the formal statement (S3) has; for
|Y| > 10 (|Z| > 10) events with equal A-neighbourhoods have X^(Y)_yy' = 0 and get no constraint.

### R3-AL3 -- CORRECT  (11:56 UTC)
Re-derived: compression of I - P to V_N is I_N - s s* (> 0 as f < 1), kappa_-(I-P) <= C <= kappa_+(I-P) compresses and
inverts (operator-monotone), s*(I - s s*)^{-1}s = f/(1-f) (Sherman-Morrison); phi(N) = 1 gives kappa_-/(1+kappa_-) <= f
<= kappa_+/(1+kappa_+); C' eigenvalues (1-k)/(2k) give f = c'/(1+c') = (1-k)/(1+k); (L) with sum|a_j|^2 = 1 - c_a gives the
c_a bounds (q_+ <= 1/8 gives c <= 1/9; isoclinic 2/3: c = 1/10, f_Z = 2/5, f_Y = 1/5).  Numerics (v_al3u3.py): on all
boundary realizations every Z- and Y-mass (= 1/3 there) and every c_a lies in the stated intervals.

### R3-U3 -- CORRECT  (11:56 UTC)
Re-derived: (M_Y)_ab = 0 and M_Y = P + C^2 give (C^2)_ab = -s_a s_b; (M_Z)_ab = 0 and M_Z = (I + P - C)/2 give C_ab = s_a s_b;
C^2 - t(I-P) (resp. C - t(I-P)) has Frobenius norm^2 sum (k^2 - t)^2 (resp. sum (k - t)^2) and entries -(1-t) s_a s_b
(resp. (1+t) s_a s_b) at uncovered pairs; summing over both orders gives the budgets (any t != 1, resp. t != -1).
Numerics (v_s18.py, v_al3u3.py): the Y-identity holds to 1e-15 even in the non-aligned (10,11,29) (M_Y = P + C^2 is pure
two-subspace geometry) with budget 0.028 <= 0.098; the Z-identity and Z-budget hold in the cap instances (M_Z = (I+K)/2 to
1e-15) and FAIL in (10,11,29) (C_ab - s_a s_b = 0.1, sum cc = 0.028 > B_Z = 0.015), confirming that the Z-part genuinely
uses alignment (M_Z = (I+K)/2), which the claim assumes.

### AL-NI -- CORRECT (computer-assisted part exact)  (11:57 UTC)
Logic re-derived: c_a >= c_- (R3-AL3), f_A(y) <= F_Y (R3-AL3), so F_Y < (n+1)c_- gives |N_A(y)| <= n; Y covers <= |Y| C(n,2)
pairs; >= 45 - |Y| C(n,2) Y-uncovered pairs with c_a c_b >= c_-^2 each contradict the budget B_Y (R3-U3).  Box bounds
re-derived: q decreasing on [1/2,1] (box near 2/3 with d < 1/6), increasing on [0,1/2] (box near 1/3 with 1/3 + d < 1/2);
F bounds by monotonicity of (1-k)/(1+k) and k/(1+k); B_Y <= (81/50) sum (k^2 - 4/9)^2 <= (81/50) 9 d^2 (4/3 + d)^2 (t = 4/9),
B_Z <= (9/32) 9 d^2 (t = 1/3).  Monotonicity in d of the three bounds is correct, so checking the threshold point suffices.
Reran neariso.py (output identical to the claim) and wrote an independent exact evaluator v_neariso.py (Fractions; B
bounded by the convex maximum over the box endpoints): Y-side n = 2 at d = 79/1000: F_Y = 0.2597103 < 3c_- = 0.2598334,
33 c_-^2 = 0.24755 > B_Y <= 0.18150 (TRUE; fails at 80/1000); Z-side n = 3 at d = 118/1000: F_Z = 0.3109784 < 4c_- = 0.3116047,
9 c_-^2 = 0.05462 > B_Z <= 0.03525 (TRUE; fails at 119/1000); exact bisection thresholds 0.07909 and 0.11843; every grid point
d = i/10000 below the thresholds passes.  The rounded interval "[0.215, 0.451]" in the statement is not inside the proved
box [1/3 - 0.118, 1/3 + 0.118] = [0.21533, 0.45133] (0.215 < 0.21533), but the criterion also holds exactly on the asymmetric
box [0.215, 0.451] (F_Z = 0.310820 < 4c_- = 0.311282, 9c_-^2 = 0.05450 > 0.03544), so the statement is true as written.
Side values (n = 2 near 1/3: 0.049; n = 3 near 2/3: 0.052) and the d = 0 reduction (F_Y = 1/5, 3c = 3/10, B_Y = 0) confirmed.

### AL-FORMS -- FIXABLE GAP (one overstated sentence; identities correct)  (11:57 UTC)
(F1) re-derived: R_Z psi = psi, R_Z v_j = -2 lam m_j - v_j = -u_j (2 lam m_j = u_j - v_j), R_Z Ysec subset R perp S_A, so
Phi = alpha* diag(1,-1,..,-1) beta with sum_y beta beta* = I (Parseval), Phi Phi* = I_10, Phi s_Y = <a|R_Z psi> = s_A,
G_AY = alpha* diag(1,kappa) beta = K Phi; Phi = 2[<a|Pi_Z|y>] - G_AY with the first term vanishing on A-Y edges, so
K Phi = G_AY = -(B_Y o Phi); for |Y| = 10 the diagonal of K = -(B_Y o Phi)Phi* is (L) for A and tr K + tr K^2 = -sigma_AY.
(F2) re-derived: G G* = M_Z = (I+K)/2, (K G)_az = <a|K eta_z> = <a|theta_z> = <a|Pi_Y|z> = 0 on A-Z edges, so
(2GG*G - G) o B_Z = 0, i.e. G = 2 B_Z o (G G* G); Frobenius product gives |G|^2 = 2|GG*|^2 <=> sum k(1-k) = 2.  Numerics
(v_synth.py): Phi Phi* = I (1.3e-15, also with Y-sectors), Phi s_Y = s_A, G_AY = K Phi, G G* = (I+K)/2, (K G)_az = <a|Pi_Y|z>,
X^(Z) = G* K G in the Z-basis, all <= 7e-16.
GAP: "For |Z| = 10 the triangle-free conditions through Y are EQUIVALENT to H = B_Z o (H H* H)" is overstated: the
equation encodes only <a|Pi_Y|z> = sum_y <a|y><y|z> = 0 on every A-Z edge, which triangle-freeness (no y with a~y~z)
implies but which allows cancellation; the converse fails in general.  Also the restriction to |Z| = 10 is unnecessary.
Corrected statement: "(F2) For every |Z|, given G G* = (I+K)/2, the conditions <a|Pi_Y|z> = 0 for all A-Z edges (a
consequence of triangle-freeness) are equivalent to G = 2 B_Z o (G G* G), i.e. H = B_Z o (H H* H) with H = sqrt2 G."
Likewise "(L) for Z when |Z| = 10" holds for every |Z| (diag G*KG = diag X^(Z) = c_z - sum q_j|c_j|^2).  Nothing downstream
depends on the overstated direction.

### AL-ISO-INT -- CORRECT  (11:57 UTC)
Re-derived: isoclinic => kappa = 2/3 (9k(1-k) = 2, and 1/3 dies by |N| = 10/4), c_a = 1/10 (R3-AL3 bounds coincide),
C = k(I-P), C_N^{-1}s_N = s_N/(k(1-f)), f = k/(1+k) = 2/5, M_Z^{-1} = P + (2/(1-k))(I-P) = P + 6(I-P); for |Z| = 10 the ten
main parts are a Parseval frame of C^10, hence an ONB, with pairwise distinct neighbourhoods (S2); 0 = f f' + 6(<s_N|s_N'>
- f f') gives <s_N|s_N'> = (5/6)(4/25) = 2/15 = |N cap N'|/10, |N cap N'| = 4/3 (exact fractions).  Consistency check of the
(F2) isoclinic remark: <a|z> = s_a s_z / f = 1/4, every a has (M_Z)_aa = 1/10 + (1/6)(9/10) = 1/4 = 4/16 (4-regular),
16 G G* = 16(I/6 + J/12) = (8/3)I + (4/3)J: non-integral, as stated.

### Addendum to AL-SPERNER-YZ (S3) and to the base of (L)  (11:58 UTC)
v_s3.py on the genuine boundary realizations (A = 10-context, both Y): X^(Y) (Y-basis) = P - sum q_j v_j v_j* and X^(Z)
(Z-basis) = P - sum q_j m_j m_j* (kappa in (0,1) blocks) to <= 7e-16, zero diagonals (= (L) for Y and Z), POS-type identity
<w|Q^(Y)|w> = 2 s s' Re X^(Y) to <= 1e-16, Re X >= -6e-17; EVERY vanishing entry (one per instance, the twin pair of the
blow-up) is a pair with equal A-neighbourhoods, exactly as (S3) allows.  Control (10,11,29): X^(Y), X^(Z) != P - Q (1e-2).
Lemma 1.1 (4|E g_x|^2 = 1 - 9c_x), on which (L) rests, holds for every event of all 21 realizations (<= 1.9e-14).

### Remark on AL-SPLIT (caveat for its use, not a gap)  (11:59 UTC)
The split realizations have twins in Y or Z (and a larger dimension).  So the reduction "exclude (|Y|,|Z|) in
{(10,12),(12,10),(11,11)}" is valid only for exclusion proofs that do NOT assume twin-freeness of Y or Z (twin-freeness of
A may still be assumed: A is never split).  Twins in Y/Z have equal A-neighbourhoods and parallel main parts, which
AL-SPERNER-YZ (S2) already accounts for (repeats <= |Z| - 10, resp. |Y| - 10).

### Correction to the CHECKS descriptions of R3-AL-CALC / AL-POS (claims unaffected)  (11:59 UTC)
check2.py's instances are described as "S18 boundary (kappa_9 = 0, A-sector q), both choices of Y".  Only one choice of Y
is S18: for Y = the context sharing the blown-up direction with A (e.g. point-C, Y = the 13-context) the pair (A,Y) has a
cap, dim(S_A cap S_Y) = 2, i.e. the OTHER boundary kappa_9 = 1 (K2), and there the twin pair's w lies in ker Q cap psi^perp
= the cap line, not in C q (v_s18.py / v_boundary.py print kappa = (1/2)^8 + {0 or 1}; |Q^{1/2} w| ~ 1e-9 = 0 in both).
Both boundaries satisfy all the identities, so the checks are, if anything, stronger than described.  Also "22 test
realizations" should read 21.

## Summary table (written 11:59 UTC; all verdicts final)
| claim          | status claimed     | verdict      | note |
|----------------|--------------------|--------------|------|
| AL-SPLIT       | proved             | correct      | caveat: reduction requires exclusion proofs not assuming twin-freeness of Y, Z |
| R3-AL-CALC     | proved             | correct      | (L), M_Z, M_Y, X = P - Q, (N_Z), (N_Y) re-derived; (L) checked on genuine kappa_9 in {0,1} boundary realizations |
| AL-DEG2        | proved             | correct      | degree 0 trivial (psi in every span) |
| GEN-3PATH      | proved             | correct      | both expansions checked on 21 realizations x 6 orders (<= 6e-16) |
| AL-POS         | proved             | correct      | two-line identity <w|Q|w> = 2 s_a s_b Re X_ab; (P1)-(P3) follow |
| AL-SPERNER-YZ  | proved             | correct      | (S3) qualifier N_A(x) != N_A(x') needed (present in statement, dropped in summary) |
| R3-AL3         | proved             | correct      | |
| R3-U3          | proved             | correct      | Y-part holds for any nine-block pair; Z-part needs alignment (fails in (10,11,29), as it should) |
| AL-NI          | computer-assisted  | correct      | exact: thresholds 0.07909 (Y, n=2) and 0.11843 (Z, n=3); rounded box [0.215,0.451] also exact-checked |
| AL-FORMS       | proved             | fixable-gap  | "equivalent to the triangle-free conditions" overstated: the equation <=> <a|Pi_Y|z> = 0 on A-Z edges (any |Z|) |
| AL-ISO-INT     | proved             | correct      | |4/3| exact |
Scripts (this folder): v_gen3path.py, v_s18.py, v_synth.py, v_boundary.py, v_al3u3.py, v_s3.py, v_neariso.py; reruns of the
attack's check1.py, check2.py, neariso.py in check1.log, check2.log, neariso.log (outputs match the claims).
