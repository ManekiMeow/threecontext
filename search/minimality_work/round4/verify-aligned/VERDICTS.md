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
