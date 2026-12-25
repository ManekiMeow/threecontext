# seven9 NOTES — rank one with seven common trine planes, exact-trine sub-case first

START: 2026-12-25 19:34:25 UTC
DEADLINE: 2026-12-25 21:14:25 UTC (100 min working time)

## Log
- 19:34 started; reading CONTEXT2..9, exclusions/13, round8 r1seven.
- 19:52 read everything. Structural findings (to be checked numerically on synthetic exact-trine models):
  (S1) EXACT-TRINE E-FORMULA: x = 10, nu_BC = 1/4. With e = b' + c' (unit; <b'|c'> = -1/2 after rephasing, 3.97(d)),
       f = unit vector of W - (B' + C') (only if d = 20; d in {19,20} by 3.78(a)), on W = psi^perp:
         E = l l^* - e e^* - (3/2) f f^*.
       Proof: (B,C) has 9 blocks with cosine 1/2 (u_j, v_j); the third trine lines w_j = u_j - v_j span W_3 and
       P_{u}+P_{v}+P_{w} = 3/2 on each block plane, so Pi_B' + Pi_C' = (3/2)P_{B'+C'} - P_{W_3}; W_3 = V_8 + Ce with
       V_8 = span(7 A-lines of the T_k, m) and A' = V_8 + Cl; E = A' + B' + C' - 3/2 on W.
       d = 19: E = ll^* - ee^*, eigenvalues +-1/2, so u_x = ||P_L g_x||^2 for EVERY event, L = span(l, e).
  (S2) coordinates: l = alpha n_8 + t w_9 + sigma n_9 + phi f (n_j = (u_j+v_j)/sqrt3), t = beta_B + beta_C = <e|l>,
       t^2 = 3(alpha^2 + sigma^2), t^2 + (3/4)phi^2 = 3/4; beta_B = (t + sqrt3 sigma)/2, beta_C = (t - sqrt3 sigma)/2.
       d = 19: t = sqrt3/2, alpha^2 + sigma^2 = 1/4 (one-parameter family), h = El = (1/2) lhat, lhat ⊥ e.
  (S3) CS bound (from 3.110(a)): every a in A has |N_B(a)| + |N_C(a)| <= 10 (rows P_a of Y_BC live on C - Q_a and
       have Gram I/4 + (3/4)s_P s_P^T > 0).
  (S4) exact-trine row identity (any exact-trine pair (X,Z)): 3c_x(1 - 3f_Z(x)) = u_x/4 - 4 sum_{z in N_Z(x)}|<g_z|Eg_x>|^2,
       i.e. n_x = 3 + U_x + 9u_x(S_x - 1/4)/(1 - u_x), S_x := (4/u_x) sum_{z in N}|<g_z|Eg_x>|^2 in [0, U_x]
       (S_x <= U_x needs |2<g_z|Eg_x>| <= sqrt(u_x u_z): true here since Eg_z in span(l,e)).
       => degree >= 4 needs U_x >= (4+5u_x)/(4+32u_x); degree >= 5 needs u_x >= 4/31; degree <= 2 needs u_x >= 4/13.
  (S5) 3D model (d = 19): Y_x = (3s_x, P_L g_x) unit in C (+) L; edge overlaps <g_x|g_y> = Y_x^T G Y_y, G = 1/3 (+) 2E|_L
       (2E|_L a reflection); column systems M^B_{N_B(c)} G Y_c = diag(1, S/2) Y_c (S = reflection e -> -e).
