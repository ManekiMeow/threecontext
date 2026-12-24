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
