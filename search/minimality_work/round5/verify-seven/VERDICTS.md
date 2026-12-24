# Referee verdicts: round 5, direction seven (H33 minimality, seven-plane case)

Start: 2026-12-24 16:18:34 UTC. Deadline: 17:08:34 UTC (50 min).

Claims to verify: SEV-BC1, SEV-HALF8, SEV-BC3, SEV-DEG, SEV-EDGE, SEV-ROW, SEV-GD, SEV-R19 (all marked proved).

## Running verdicts

### 16:28 UTC: inputs read, attack scripts rerun
Read CONTEXT2-5, exclusions/13 (3.52-3.72), seven/NOTES.md, round4/rank1/NOTES.md (RK1-7 (S1)-(S10), GP8, RK1-8),
round4/verify-rank1/VERDICTS.md, exclusions/03 (Cor 3.2, Thm 3.10), exclusions/01 (Thm 3.1).
Reran seven/check_bc.py (60 configs, all errors <= 7.4e-15, reproduces NOTES) and seven/check_rowid.py (21 realizations,
1592 pairs, row identity 5.1e-15, operator identity 3.6e-14): reproduced.
Independent model ref_synth.py + ref_check.py (log ref_check.log): 70 synthetic seven-plane configurations,
(|C|, dim R') in {(10,2),(10,3),(10,4),(11,3),(11,4),(12,4),(12,5)}, GENERIC complex b' and C' (C' NOT orthogonal to
l_perp, unlike synth_bc.py), triple constraint (S2) solved by a root search, random complex frame. All errors <= 1.2e-14.

### SEV-BC1 -- FIXABLE GAP (scope only; all formulas correct) (16:28)
Re-derived. N = span(m, phat) is Pi_B-, Pi_C-invariant with B_N = C y_N, C_N = C z_N, <y_N|z_N> = -1/2 ((S1), verified
round 4); since P_N commutes with Pi_B, B_R = C y_N + (B_R cap N^perp) = C y_N + C b', likewise C_R = C z_N + C'.
(a) Pi_C y_N = -z_N/2, Pi_B z_N = -y_N/2 => y_N -> y_N/4; Pi_C b' = P_C' b' (b' perp psi, T_k, N), Pi_B P_C' b' =
nu_BC b' (<y_N|P_C' b'> = 0); cross entry <y_N|Pi_C|b'> = -<z_N|b'>/2 = 0; trine B-lines -> 1/4. Correct.
(b) z_N -> z_N/4; c in C' -> <b'|c> P_C' b' = w<w|c>; cross terms vanish (w in C' perp N). Correct; x = 10 form correct.
(c) Pi_B Pi_C Pi_B = P + P_B' Pi_C P_B' (cross terms vanish); squared cosines = 1/4 (x8: trine B-lines, y_N) and nu_BC;
block (y_N, -z_N): kappa = 1/2, p = (y_N - z_N)/sqrt3 = phat, m = y_N + z_N = m. Correct.
nu_BC < 1: Cor 3.56(1) (10-context B, partner A with 10 <= 11 events) gives S_B cap S_C = C psi -- valid for all x.
nu_BC > 0: the NOTES cite Cor 3.62, which covers only x <= 12; for every x Theorem 3.60 does it (8 blocks + B-sector
for the 10-context B would force >= 12 events in the third context A, which has 10).
Numerics (ref_check.log): (a) 5.0e-16, (b) 5.6e-16, exactly eight cosines 1/2 and ninth = sqrt(nu_BC) (1.3e-15),
exactly 9 nonzero cosines, nu_BC in [0.007, 0.943]; Gram entry <g_b|Pi_C|g_b''> = (3/4)s s'' + (nu_BC - 1/4)conj(y_b)y_b''
on random event bases of S_B (6e-16).
GAP (scope): the statement covers x >= 10 and says "by R3-F6 and RK1-8(a) it then has exactly seven common trine planes".
RK1-8(a) (and twoten NT) is proved only for the open partitions x in {10,11,12}: its step nu_B > 0 uses Cor 3.62, and for
x >= 13 Theorem 3.60 gives only |C| >= 13, no contradiction. So for x >= 13 eight planes are not excluded by the cited
results. FIX: restrict to x in {10,11,12} (the only relevant cases), or keep x >= 10 with "exactly seven common trine
planes" as an explicit hypothesis; cite Thm 3.60 (not Cor 3.62) for nu_BC > 0. Formulas (a)-(c) then hold verbatim.

### SEV-EDGE -- CORRECT (16:27)
E psi = 0, E = 0 on the trine planes. E y_N: Pi_A y_N = m/2 + (sqrt3/2) alpha l (A_R = span(l, m), <l|y_N> =
(sqrt3/2) alpha), Pi_C y_N = -z_N/2, so E y_N = (m - y_N - z_N)/2 + (sqrt3/2) alpha l = (sqrt3/2) alpha l.
E b' = beta l + b' + P_C' b' - (3/2) b' = beta l + e_C (Pi_A b' = <l_perp|b'> l = beta l). With g = s psi + trines + x y_N
+ y b': Eg = ((sqrt3/2)alpha x + beta y) l + y e_C and <l|g> = (sqrt3/2) alpha x + beta y. For g in S_C, <b'|g> =
<b'|P_C' g> (b' perp psi, trines, N), so <e_C|g> = <b'|g>/2. Edge formula = step 1 of Lemma 3.54 (Lemma 3.59 quotes it).
Numerics: 350 random vectors, all four identities <= 9.7e-16.

### SEV-ROW -- CORRECT (identities); one informal remark imprecise (16:27)
General row identity re-derived (s_x(1-3f) = 2 sum_N s_z conj(e_z) real; 2<g_x|Pi_Z E g_x> = 3c_x(1-3f) +
4 sum_N |e_z|^2; subtract 4||Pi_Z E g_x||^2). Delta(g) recomputed term by term: Pi_C E g = lam Pi_C l + (y/2) P_C' b',
Pi_C l = -(sqrt3/2) alpha z_N + P_C' l_perp, 4||Pi_C E g||^2 = 3a^2|lam|^2 + 4|lam|^2||P_C'l_perp||^2 + nu_BC|y|^2 -
4 tau Re(conj(lam)y) (tau = 3a^2/(8beta), (S6)), 2<g|Pi_C E g> = (sqrt3/2)a conj(x) lam - 2tau conj(y) lam + nu_BC|y|^2;
with (sqrt3/2) a conj(x) = conj(lam) - beta conj(y) and 4nu_C = 3a^2 + 4||P_C' l_perp||^2 this is exactly the stated
complex formula (beta + 2tau = gamma, 4tau = (3/2)a^2/beta). For events Delta is real (row identity), gamma > 0 gives
Im(conj(y_b)lam_b) = 0 (consistent with (S10)), and gamma - 4tau = delta. <g_c|E g_b> formula from SEV-EDGE. The form
(1-4nu_C)lam^2 - delta y lam has determinant -delta^2/4 < 0 for delta != 0: indefinite. Numerics: complex formula
9.5e-16 (350 vectors), Re part = (1-4nu_C)|lam|^2 - delta Re(conj(y)lam) 9.5e-16, <g_c|Eg> 4.9e-16.
NIT (remark, not mathematics): "this is the only step of Lemma 3.68 that fails for (B,C)" is imprecise: (T1) fails for B
(Omega_B has rank two, (S6)), so steps 1-2 of Lemma 3.68 do not transfer either (they are not needed, GP8 needs only
(T2)); and the degree bounds need f <= 1/3 in BOTH directions (row f_C(b) and column f_B(c)); the column direction is
not analysed. Accurate version: "the missing ingredient is the degree bound (all B-C degrees <= 3); the row-formula route
to f_C(b) <= 1/3 gives no sign".

### SEV-GD -- CORRECT (16:27)
Pi_Z E + E Pi_Z = (Pi_Z Pi_X + Pi_X Pi_Z) + (Pi_Z Pi_Y + Pi_Y Pi_Z) - Pi_Z - 3P; compress: 2 Pi_X Pi_Z Pi_X +
Pi_X(E^2 - 1/4 + (9/4)P)Pi_X - Pi_X Pi_Z Pi_X - 3P (Prop 3.72's (F-1)(F-2) identity, (F-1)g = (Pi_Y+Pi_Z)g on S_X).
Correct. Remark: only psi in S_X cap S_Y cap S_Z is used (EP = PE = 0), so the operator identity holds for ANY three
subspaces with a common unit vector psi (checked on synthetic configurations: 3.7e-16). Precision: for general g in S_X
the closed form equals 2 Re<g|Pi_Z E|g> - 4||Pi_Z E g||^2 = Re Delta(g) (Delta of SEV-ROW is complex off events; checked
5.6e-16); at events <g_x|Pi_Z E|g_x> is real, so the stated defect is exact. At events, Lemma 1.1 turns it into
Delta(g_x) = ||Pi_Z g_x||^2 - 3c_x - 4||Pi_Z E g_x||^2 (this is the form check_rowid.py tests).

### SEV-HALF8 -- CORRECT (16:31)
(T2): Pi_B Pi_C Pi_B = P + X, X = P_B' Pi_C P_B' Hermitian on B' (cross terms vanish as Pi_C psi = psi, psi perp B');
squared principal cosines of (B', C') = eigenvalues of X (no cap since S_B cap S_C = C psi); with W an (|B|-2)-dim
subspace of the 1/4-eigenspace, B' - W = Cl is X-invariant, so X = P_W/4 + nu ll^*, nu real. Correct.
GP8 re-derived for (B, C) with y_b = <l|g_b>: (b,b'') entry (3/4)s s'' + (nu - 1/4)conj(y_b)y_b''; zero on a D-edge;
nu = 1/4 => no D-edge; K < 0 => one phase, against sum c_b r_b = <l|psi> = 0; K > 0 => r alternates sign along edges,
D bipartite, |r| = R / S, PR = QS, 1 = sum|y|^2 = PR^2 + QS^2 = RS(P+Q) = RS => nu = 1 => l in (S_B cap S_C) - psi = 0.
Only (T2), positivity, |B| >= 2 and S_B cap S_C = C psi are used. Correct.
Counting re-derived: every event has a neighbour in each other context (positivity); deg_c in {1,2,3} gives
ij <= floor(deg_c^2/4) <= deg_c - 1 (needs deg_c >= 1, which holds); s(n-s) <= e_BC - |C| <= 3n - 10 < 3(n-3), and
s(n-s) is increasing on s <= n/2, so s <= 2; b in S must meet n - s >= 8 events through <= 3 x 2 = 6 slots. Correct.
Numerics: (i) ref_comb.py: 9985 random bipartite graphs B(10) x C(10,11,12,15) with all degrees in {1,2,3}: D_C^B always
connected; greedy covering never exceeds the proof's bounds (s = 1: 6 of 9 pairs, exactly the bound); a graph with one
C-degree 4 and disconnected D exists (confirms dead end 3). (ii) ref_half8.py: CONTRARY to the agent's "no event-level
test instance", the general lemma HAS instances among the 21 test realizations: the (10,12) and (10,13) pairs of the point
blow-ups, the complex point-C blow-up, the degenerate splits, the point split (10,12,12) (both pairs) and the (10,13,13)
split -- 8 ordered pairs with S_X cap S_Y = C psi and cosine 1/2 of multiplicity exactly 8 = |X| - 2 (nu = 0, l = the
A-sector). In all 8: (T2) with one line holds to 5.0e-15, D_Y^X is disconnected (no edges at all, 10 components), and
cross-degrees 4 (and 5) occur. Consistent with every conclusion of SEV-HALF8.

### SEV-BC3 -- CORRECT (16:31)
Hypotheses of SEV-HALF8 for (B,C): |B| = 10, |C| >= 10, S_B cap S_C = C psi (Cor 3.56(1) with the 10-context B and A),
multiplicity of 1/2 >= 8 = |B| - 2 (SEV-BC1(c)); l = b' by SEV-BC1(a). For |C| = 10, principal cosines are symmetric, so
(C,B) also has >= 8 = |C| - 2 half-cosines; (T2) with l = c' is SEV-BC1(b). Equivalent form: D disconnected iff some
nonempty proper union S of components has no D-edge to B - S iff every cross pair has a common C-neighbour; the smaller
side has <= 5 vertices. Refinement: phi(rho) = -K/conj(rho) is an involution of C - {0} (K real, K != 0), so Z joins the
class rho completely to the class phi(rho), fixed points (|rho|^2 = -K, only for K < 0) give cliques, no edge inside a
non-fixed class (|rho|^2 > 0 != -K), r = 0 gives no pair; nu_BC = 1/4 gives no D-edge. All correct.
(Scope: inherits SEV-BC1's x >= 13 caveat; for x >= 13 the disconnection of D_C^B also holds with eight planes, since the
eight common trines then give the eight half-cosines of (B,C) directly.)

### SEV-DEG -- CORRECT (16:31)
Degree statement = counting part of SEV-HALF8 with n = 10, |C| >= 10, against SEV-BC3. Mass version: Cor 3.2's proof
gives no rigid events in the 10-contexts of every (10,10,x) (statement in exclusions/03 lists x <= 12, the proof works for
all x); deficits sum to 1/9; four events of mass <= 1/3 carry deficit >= 1/9 (all of it), leaving six rigid events; five
or more carry > 1/9. So f_C(b) <= 1/3 => |N_C(b)| <= 3 when |C| = 10, and f_B(c) <= 1/3 => |N_B(c)| <= 3. Correct.
Remark: the parenthetical "(so seven common trine planes)" is justified only for x <= 12 (RK1-8(a)); but the conclusion
(a B-C degree >= 4) holds for every rank-one 10-context A of every (10,10,x), x >= 10: with eight planes the common
trines give (B,C) eight half-cosines and SEV-HALF8 applies directly. So the statement is true as written.

### SEV-R19 -- CORRECT (16:31)
d = 19: dim R = 19 - 15 = 4, so dim R' = 2 (plain dimension count); l_perp, b', c' in R'; (S2) makes the triple product
real negative, so no overlap vanishes and b' is not parallel to l_perp (else the triple product = |l_perp|^2|<e|c'>|^2 >= 0).
Rephasings as stated give c1 = <e|c'> real (from <c'|l_perp> real) and c2 real (sin a != 0). (S5): lam_a conj(mu_a) real;
(S10): x_b conj(y_b) real; for C (|C| = 10) RK1-ID(e) with v1^C = -(sqrt3/2)a z_N + <c'|l_perp>c', w_C = -(sqrt3/2)a z_N +
2beta<c'|b'>c' gives Im(<w_C|g_c><g_c|v1^C>) = a1(k + a2) Im(x_c conj(y_c)) with a1, k, a2 > 0, so x_c conj(y_c) is real.
Numerics (ref_r19.py): 40 d = 19 configurations, coordinates of b', c' in (e, f) real to 4.5e-14, <c'|l_perp> <= -0.0075.
Nits: a lies in (0, pi/2) (cos a = beta/|l_perp| > 0, sin a != 0); the stated (0, pi/2] is a harmless superset.
Strengthening (not needed): the subspace configuration is real in EVERY (10,10,x) seven-plane case, any d: the only phase
invariant of (l_perp, b', C') is arg<l_perp|b'><b'|P_C'|l_perp>, real by (S2) (checked: Gram matrix of
(l_perp, b', P_C'l_perp, P_C'b') real to 3e-15 after rephasing b', for dim R' up to 5, |C| up to 12).

### Addendum to SEV-BC1 (16:34)
nu_BC in (0,1) follows from (S2) alone, for every x and already at the subspace level (as the round-4 referee noted for
kappa_9): <l_perp|b'><b'|P_C'|l_perp> = -(3/8)alpha^2 != 0 forces P_C' b' != 0 (nu_BC > 0), and b' in C' would make the
product |<l_perp|b'>|^2 > 0 (nu_BC < 1). So the Cor 3.62 citation is not even needed; the only scope gap of SEV-BC1 is
"exactly seven planes" for x >= 13 (RK1-8(a)/NT cover x <= 12 only).
Also checked: "Lemma 3.68 is the case Delta = 0" (SEV-GD): with Eg_a = lam_a h and v = 2 Pi_X h, 2<g_a|Pi_X E g_a> =
nu|lam_a|^2 = 4||Pi_X E g_a||^2, so Delta = 0 and the row identity reduces to step 3 of Lemma 3.68. Correct.

## SUMMARY (16:35 UTC, before the 17:08 deadline)

| claim | status claimed | verdict | note |
|---|---|---|---|
| SEV-BC1 | proved | fixable-gap | (a)(b)(c) correct (re-derived; 70 independent generic configs <= 6e-16); nu_BC in (0,1) follows from (S2) alone; scope gap: "exactly seven planes" for x >= 13 is not covered by RK1-8(a)/NT (x <= 12) -> restrict to x <= 12 or assume seven planes |
| SEV-HALF8 | proved | correct | (T2) linear algebra, GP8 and counting re-derived; 9985 random degree-<=3 graphs all connected; 8 event-level instances in test realizations (point blow-ups/splits, nu = 0): (T2) 5e-15, D disconnected, degrees 4 occur |
| SEV-BC3 | proved | correct | follows from SEV-BC1 + SEV-HALF8; refinement (involution rho -> -K/conj(rho)) correct; inherits S7 scope (conclusion also holds with eight planes) |
| SEV-DEG | proved | correct | counting + Cor 3.2 (proof valid for all (10,10,x)); conclusion holds for every rank-one A in every (10,10,x), seven or eight planes; parenthetical "(so seven planes)" proven only for x <= 12 |
| SEV-EDGE | proved | correct | re-derived; <= 9.7e-16 |
| SEV-ROW | proved | correct | complex Delta formula re-derived term by term (9.5e-16), reality, indefiniteness; nit: "only step of Lemma 3.68 that fails" is imprecise ((T1) fails for B; the column direction f_B(c) <= 1/3 is equally needed and not analysed) |
| SEV-GD | proved | correct | holds for any three subspaces with common psi; exact stated form on 21 realizations / 1592 pairs 2.6e-15, operator 3.6e-14; off events the closed form is Re Delta |
| SEV-R19 | proved | correct | real basis re-derived and checked (4.5e-14); a in (0, pi/2); subspace reality in fact holds in every (10,10,x) seven-plane case, any d |

No claim is wrong. Files: ref_synth.py, ref_check.py (+log), ref_rowid.py (+log), ref_comb.py (+log), ref_r19.py (+log),
ref_half8.py (+log) in this folder.
