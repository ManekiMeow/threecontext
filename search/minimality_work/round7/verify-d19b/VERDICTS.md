# Verdicts for direction d19b (referee)

Start: 2026-12-25 07:08:29 UTC. Deadline: 07:58:29 UTC (50 min working time).

Files read: CONTEXT2-7, exclusions/13 (Prop 3.72, Prop 3.83, Lemma 3.54 step 1 as quoted in 3.83/3.84), round6/verify-d19
(R6-MIN statement and margin), d19b/NOTES.md (final report), all d19b scripts. Attack scripts re-run (same output as logs).

## KF19: CORRECT (07:14)
Re-derived every step by hand:
* (1) E psi = 3psi - 3psi = 0; E Hermitian, so ran E is in W and E psi_{X-T} = -E psi_T.
* (2) v in X': Pi_X v = v, Pi_Y v = P v + Y'v = Y'v, Pv = 0, so Ev = (Y' + Z' - 1/2)v = Nv; tr(P_U E^2) = sum |E u_i|^2
  = sum |N u_i|^2 = tr(P_U N^2) for U in X'.
* (3) For v in span{g_y: y not in T}, <psi|v> = <psi_{X-T}|v>; so U'_T = that span minus C psi_{X-T}, dim 9 - t, inside X';
  tr = sum_{y not in T}|Eg_y|^2 - |E psi_{X-T}|^2/(1-m(T)); with Lemma 1.1 and sum_X u = 1: value 2c_x/(1-c_x) for T = {x}
  ((c/4)(9 - (1-9c)/(1-c)) = 2c/(1-c)). U'_{x} = X' cap w_x^perp (both 8-dim, one contains the other; Prop 3.83(e)).
* (4) Halmos: dim Y' = dim Z' = 9 gives dim(Y' cap Z'^perp) = dim(Y'^perp cap Z'); dim Y' + dim Z' = dim W gives
  dim(Y' cap Z') = dim(Y'^perp cap Z'^perp); 9 blocks; N = 1/2 +- k_j; (1/2-k)^2 <= 1/4 <= (1/2+k')^2, so the nine
  smallest eigenvalues of N^2 (as a multiset) are the (1/2-k_j)^2. (iii) is the trace in an orthonormal eigenbasis.
* (5) Ky Fan minimum principle on W; (iv) is T = empty (tr(Pi_X E^2) = 1/4).
Numerics (ref_kf19.py / ref_kf19.log, own code):
* 60 synthetic d = 19 models (real/complex; generic, with a k = 1 block, with a k = 0 block): spec(N|W) = {1/2 +- k_j}
  to 2e-15; tr(P_U E^2) = tr(P_U N^2) to 1e-14; Ky Fan for random U in X' (r = 1..9) never violated; block identity (iii)
  with my own eigenvectors to 1e-14; the U'_T trace formula (pure algebra) for |T| = 0..9.
* projection model (E^2 = 1/36 on W, all c = 1/10): (ii) to 4e-16, (i) for all sizes |T| = 0..9 (sampled), equality
  attained (min gap -8e-17); Lambda_8 gaps 0, 0.174, 0.174 as claimed.
* 21 rlz.py realizations (genuine GHZ, all sizes): identity tr(P_{U'_T}E^2) = (1/4)sum_{X-T}u - |E psi_T|^2/(1-m(T)) on
  8486 (context, T) cases to 2e-14; general Ky Fan form (sum of the |X|-1-t smallest eigenvalues of N^2 on W <= RHS)
  never violated (min -3e-15, attained with equality in H33-type cases); 2c/(1-c) for all 90 events of 10-event contexts.
Attack scripts re-run (check_deg1, check_kf19, check_colb, check_line, consts): output identical to the attack's logs.

## PRIOR-COLID: CORRECT (07:16)
psi = sum_X s_x g_x (s_x = <psi|g_x> > 0), so s_y = <g_y|psi> = sum_{x in N_X(y)} s_x <g_y|g_x>. Edge formula re-derived:
for x ~ y, <g_y|Pi_Z|g_x> = sum_z <g_y|g_z><g_z|g_x> = 0 (triangle-free), so <g_y|F|g_x> = 2<g_y|g_x> and
F = E + 3/2 + (3/2)P gives <g_y|g_x> = 3 s_x s_y + 2<g_y|E|g_x> (on edges only). Summing: s_y(1 - 3f) = 2<g_y|E psi_N>
(the right side is therefore real). Numerics (ref_deg1.py, own code): 1598 (event, context) pairs of the 21 rlz.py
realizations (base, extra incl. degenerate c = 0 events, splits), max error 3.3e-15.

## DEG1-KF: CORRECT (07:16)
delta = 2c_a/(1-c_a) <= (2/25)/(24/25) = 1/12 by Prop 3.83(b) (c_a <= 1/25; the cited statement says exactly this).
(a) = KF19(ii) at x = a. (b), (c): all terms of (iii) are >= 0 and (1/2+k_j)^2 >= 1/4, so sum_j pi_j <= 4 delta and each
term <= delta. (d): sum_A c = 1 (psi in S_A), each c_x <= 1/9 (u >= 0), so c_x >= 1 - c_a - 8/9; 1/9 - 1/25 = 16/225;
u_x = 1 - 9c_x <= 9c_a <= 9/25. Numerics: as KF19 (the inputs (ii), (iii) are tested there with equality cases).

## DEG1-LINE: CORRECT (07:17)
(a) S_A = C psi + C w^_a + U' orthogonally; <w^_a|g_x> = -s_a s_x/sqrt(1-c_a) (orthonormality); E psi = 0,
E w^_a = E g_a/sqrt(1-c_a). sum_{x != a}|v_x><v_x| = P_U'(Pi_A - g_a g_a^*)P_U' = P_U' (U' in S_A, U' perp g_a: for v in U',
<g_a|v> = s_a<psi|v> + <w_a|v> = 0), so the sum is tr(P_U'E^2) = 2c_a/(1-c_a) (KF19 step 3).
(b) Prop 3.72(a) (cited correctly) plus |E g_a|^2 = (1-9c_a)/4: s_a s_x [9/4 - (1-9c_a)/(4(1-c_a))] = 2 s_a s_x/(1-c_a).
Remark: (a), (b) and the general form of (c), m(Z_a) <= (1-c_a)^2 u_a tau_a/(16 c_a), hold for contexts of any size.
(c) x in Z_a: Re<Eg_a|Ev_x> <= -2 s_a s_x/(1-c_a), Cauchy-Schwarz with |Eg_a| = sqrt(u_a)/2, sum over Z_a and (a):
m(Z_a) <= (1-c_a)u_a/8 (u_a = 0: Z_a empty). (d) 8(2/9 - 2c_a) - (1-c_a)(1-9c_a) = 7/9 - 6c_a - 9c_a^2 > 0 on
[0, 1/25] (0.523 at 1/25); Re T > 0 implies T != 0, i.e. a 3-path (T is the path sum). (e) u_a <= 4/163 gives
c_x <= m(Z_a) <= u_a/8 <= 1/326, against R6-MIN (round 6, verified: c > 1/326 for every event of a 10-context whose
other contexts have 10 events; the certificate shows strict exclusion at c = 1/326).
Numerics (ref_deg1.py): decomposition (a) to 3e-14 and sum identity to 7e-15 on all events of the 21 realizations;
(b) on 10332 ordered pairs to 2.5e-15; (c) general form never violated (max excess 7e-16, 104 pairs with Re T <= 0),
10-event form never violated (5e-16). (d) and (e) have no test instance (no degree-one event, no d = 19 realization):
proof only, re-derived above.

## DEG1-COL: CORRECT (07:18)
a in N_A(b) (Prop 3.83(a): <g_b|g_a> = s_a/s_b). Summing DEG1-LINE(a) with weights s_x over M:
E psi_M = -(s_a m/(1-c_a)) E g_a + E P_U' psi_M. Edge (a, b): <g_b|E|g_a> = (s_a/(2s_b))(1 - 3c_b). Inserting in
PRIOR-COLID at (y, X) = (b, A), f_A(b) = c_a + m, times s_b:
c_b(1 - 3c_a - 3m) = c_a(1 - m/(1-c_a))(1 - 3c_b) + 2 s_b <g_b|E P_U' psi_M>; the -3c_a c_b terms cancel and the rest
is c_b - c_a - mK. Bound: E P_U' psi_M in W, so <g_b|.> = <w_b|.>, |w_b| = sqrt(1-c_b); |E P_U'|_op^2 <= tr(P_U'E^2)
= delta; components of psi_M along psi and w^_a are m and -s_a m/sqrt(1-c_a), |psi_M|^2 = m, so
|P_U' psi_M|^2 = m - m^2/(1-c_a). K > 0: c_a(1-3c_b) < c_b(1-c_a) iff c_a - c_b < 2c_a c_b, true as c_a < c_b.
Numerics (ref_deg1.py): the general identity (no degree hypothesis, with <g_b|E g_a> in place of the degree-one value)
on all 5566 directed edges to 3e-15; |P_U' psi_M|^2 formula to 2e-15; the general bound
|<g_b|E P_U'psi_M>| <= sqrt(1-c_b) sqrt(tau_a) |P_U'psi_M| never violated (attained: max ratio 1.000), and the
alternative bound (sqrt(u_b)/2)|P_U'psi_M| (in NOTES only) never violated (5e-16).

## DEG1-NB: CORRECT (07:19)
All four cases re-derived line by line (m-ranges from DEG1-KF(d); R < 2 sqrt2 s_a s_b sqrt(m(1-m)) from
(1-c_b)/(1-c_a) < 1 and m^2/(1-c_a) >= m^2; k=1: L >= c_b(2/3 - rho), m(1-m) <= 8/81; k=2: K <= 3c_b - (2/3)c_a,
L >= c_b/3 - (23/27)c_a, m(1-m) <= 14/81; k=4: K >= 3c_b - c_a/(1-c_a) > 0, (4/9 - 4c_a)/(1-c_a) <= 4/9,
12c_a c_b <= (4/3)c_a, -L >= c_b/3 - (7/9)c_a, m(1-m) <= 20/81; k>=5: m/(1-c_a) <= 1, -L >= c_b(3m-1) >=
c_b(2/3 - (5/3)rho)). When the lower bound for |L| is negative, the stated inequality alpha rho + beta sqrt(rho) > gamma
holds trivially, so the case split is complete. Roots: own sympy derivation (ref_nb.py) reproduces all four closed forms
exactly (0.23539750, 0.05822312, 0.04504669, 0.11378022); 0.045 < rho_5, so rho <= 0.045 leaves only n = 4.
n = 2 bound on c_b: d/dc (1-9c)/(1-3c)^2 = -(3+27c)/(1-3c)^3 (sympy), f decreasing, f(0.09773) = +1.2e-4,
f(0.09774) = -3.8e-5, f(0.0978) = -1.0e-3 (exact rationals): c_b < 0.0978 (indeed < 0.09774, root 0.0977376).
Brute-force scan of the EXACT DEG1-COL inequality (500 x 700 x 300 grid in c_b, rho, m with all constraints):
min feasible rho = 0.2555 (n=2; analytic limit 1/4 as c_b -> 0), 0.0602 (n=3), 0.0525 (n=5), 0.154, 0.250, 0.334,
0.571 (n=6..9), none for n = 10; n = 4 feasible down to the grid floor (no constraint, as stated); n = 2 with
Prop 3.83(b): max feasible c_b = 0.0960 < 0.0978. All thresholds of the proof are valid (and not sharp).
Symbolic re-check of all scalar algebra (ref_alg.py / ref_alg.log, sympy): 2c/(1-c); LINE(b) coefficient 2/(1-c_a);
LINE(c) bound; LINE(d) polynomial 7/9 - 6c - 9c^2 (only positive root 1/9; 2944/5625 at 1/25); 4/163 -> 1/326; the
degree-one specialization of the COL identity and the |P_U'psi_M|^2 formula; K > 0 criterion; the NB constants
8/9, 4 sqrt7/9, 4 sqrt10/9, sqrt2 and the k = 2, 4 lower bounds. All True.

## SUMMARY (07:18; written before the deadline 07:58 because every claim has a verdict)
| claim | attack status | verdict |
|---|---|---|
| KF19 | proved | correct |
| DEG1-KF | proved | correct |
| DEG1-LINE | proved | correct ((a), (b) and the general form of (c) hold for contexts of any size; (d), (e) proof only, no test instance) |
| PRIOR-COLID | proved | correct |
| DEG1-COL | proved | correct |
| DEG1-NB | proved | correct (thresholds valid, not sharp: scan gives 0.2555/0.0602/0.0525/0.154 vs 0.2354/0.0582/0.0450/0.1138) |

Limits: no realization in d = 19 and no realization with a positive degree-one event is known, so DEG1-LINE(d), (e),
DEG1-COL in its degree-one form and DEG1-NB are verified by line-by-line re-derivation plus checks of their general
(no-degree) forms on 21 genuine realizations and a brute-force scan of the exact scalar inequality. Dimension 19 is not
excluded by these results. Referee files: ref_kf19.py/.log, ref_deg1.py/.log, ref_nb.py/.log, ref_alg.py/.log.
(Side effect noted: re-running check_kf19.py created d19b/__pycache__; removed.)
