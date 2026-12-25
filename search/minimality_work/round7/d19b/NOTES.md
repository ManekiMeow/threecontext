# NOTES d19b (round 7, direction d19b: dimension 19)

Start: 2026-12-25 06:29:25 UTC
Deadline: 2026-12-25 07:39:25 UTC (70 min working time)

## Log
- 06:29-06:33 read CONTEXT2-7, round6/d19/NOTES.md, verify-d19/VERDICTS.md, exclusions/13 Props 3.82-3.85.

## entry 1 (06:34): first observations for a degree-one event in d = 19 (to be proved/checked)
Setting: d = 19, a in A, N_B(a) = {b}; w_a = g_a - s_a psi, U' = A' cap w_a^perp (8-dim), delta := 2c_a/(1-c_a) <= 1/12.
(O1) On A' = C w^_a (+) U' (w^_a = w_a/|w_a|): ||E w^_a||^2 = (1-9c_a)/(4(1-c_a)), tr(P_U' E^2) = delta (Prop 3.83(e)):
     E on S_A is "near rank one" with line w^_a.
(O2) (Ky Fan) N := B' + C' - 1/2 on W has eigenvalues 1/2 +- kappa_j(BC); for v in U' (subset A'), E v = N v.  So
     sum of the 8 smallest (kappa_j(BC) - 1/2)^2 <= tr(P_U' N^2) = delta = 2c_a/(1-c_a) <= 1/12.
(O3) Rayleigh: e_a^T M e_a with M = Gram of Pi_A Pi_B Pi_A in the A-basis: w^_a has <w^_a|B'|w^_a> = q :=
     c_a(1-c_b)/(c_b(1-c_a)); so min_j kappa_j(AB)^2 <= q.
