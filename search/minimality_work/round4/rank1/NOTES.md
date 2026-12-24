# Round 4, direction rank1: low-rank E on a ten-event context (exclude rank-one Omega)

Setting: A a 10-event context of a positive realization of (10,10,10), (10,10,11), (10,10,12) or (10,11,11), any d;
Y, Z the other two contexts. Omega = 4 E Pi_A E, r = rank Omega = rank(E|S_A). Rank one: E g = <l|g> h on S_A,
l unit in A' = S_A - psi, h = E l, ||h|| = 1/2 (tr Omega = 4||h||^2 = 1), lam_a := <l|g_a>, |lam_a|^2 = u_a = 1 - 9c_a.
U := ker E cap A' = A' - Cl (dim 8).

## entry 0 (11:20 UTC) start; read CONTEXT2-4, exclusions/13, frame entry 6, twoten NT/TRINE, d20 Lemma T / (i-gen).

## entry 1 (11:40 UTC) rank-one identities (PROVED, derivations below; numerical checks: entry 2)
(R1) For u in U: (Pi_Y + Pi_Z) u = u/2; p_u := (Pi_Y - Pi_Z) u lies in the 3/2-eigenspace of Pi_Y + Pi_Z, ||p_u||^2 =
     (3/4)||u||^2, p_u perp U, psi; <u'|Pi_Y|u> = <u'|Pi_Z|u> = <u'|u>/4 (u, u' in U); span(u, p_u) is invariant under
     Pi_Y, Pi_Z, which are two lines there at 60 degrees, each at 60 degrees to u ("near-trine plane").
     [= frame entry 6 (i); proof: Eu = (Pi_Y + Pi_Z - 1/2)u = 0; (Pi_Y+Pi_Z-1)^2 + (Pi_Y-Pi_Z)^2 = 1, anticommute.]
(R2) TRIPLE PRODUCT: <l|Pi_Y Pi_Z|l> = 0, i.e. Pi_Y l perp Pi_Z l.  More generally for rank r with ONB l_1..l_r of
     A' - U: sum_i <l_i|Pi_Y Pi_Z|l_i> = (1 - r)/8.
     Proof: tr(Pi_A Pi_Y Pi_Z) = sum_a <Pi_Y g_a|Pi_Z g_a> = 0 (triangle-free). In an ONB of S_A: psi gives 1; u in U:
     <Pi_Y u|Pi_Z u> = <u/4 + p/2 | u/4 - p/2> = 1/16 - 3/16 = -1/8 (p perp u). So 1 - (9-r)/8 + sum_i <..> = 0.
(R3) kappa_X := P_U (Pi_X - Pi_W) l  (X in {Y,Z}, W the other; kappa_W = -kappa_X).  Then
     P_U Pi_X l = kappa_X/2,  Pi_A Pi_X Pi_A = P + P_U/4 + nu_X l l^* + (kappa_X l^* + l kappa_X^*)/2,  nu_X = ||Pi_X l||^2,
     and P_U (2 Pi_X h) = kappa_X, <l|2 Pi_X h> = nu_X (real).
     Proof: <u|Pi_X l> = <Pi_X u|l> = <u/4 + p_u/2|l> = <p_u|l>/2 = <u|(Pi_X - Pi_W) l>/2 for u in U, l perp U.
     2 Pi_X h = 2 Pi_X E l = Pi_X l + 2 Pi_X Pi_W l (E l = (Pi_X + Pi_W - 1/2) l since Pi_A l = l, P l = 0);
     <u|Pi_X Pi_W l> = <Pi_W Pi_X u|l> = <-u/8 + p_u/4|l> = <p_u|l>/4, so <u|2Pi_X h> = <p_u|l> = <u|kappa_X>;
     <l|2Pi_X h> = nu_X + 2<l|Pi_X Pi_W|l> = nu_X by (R2).
(R4) kappa_X = 0 iff every u in U has Pi_A p_u in C l with <l|p_u> = 0, i.e. iff U0 = U (eight common trine planes).
     With exactly seven planes (U0 = U - Cm, m unit): kappa_X = k_X m, k_X = <m|(Pi_X - Pi_W) l> = <p_m|l> != 0.
(R5) ROW / COLUMN FORMULAS (rank one, any number of planes).  phi_x := <2 Pi_X h|g_x> = 2<h|g_x>, v1 := Pi_X l,
     v2 := 2 Pi_X h = v1 + w_X, w_X := 2 Pi_X Pi_W l (w_X perp v1 by (R2)).  Edge formula <g_a|g_x> = 3 s_a s_x + conj(lam_a) phi_x.
     row:  3 c_a (1 - 3 f_X(a)) = |lam_a|^2 (nu_X - sum_{x in N_X(a)} |phi_x|^2) + lam_a <g_a|kappa_X>      (a in A)
     col:  3 c_x (1 - 3 f_A(x)) = <v2|g_x><g_x|v1> - |phi_x|^2 sum_{a in N_A(x)} |lam_a|^2                (x in X)
     Proof: expand psi and v2 = sum_x conj(phi_x) g_x in X (row), psi and l = sum_a conj(lam_a) g_a in A (col);
     <g_a|v2> = <Pi_A g_a|v2> = conj(lam_a) nu_X + <g_a|kappa_X> by (R3).
     Gram (from R3): a != a' with N_X(a) cap N_X(a') empty:
       0 = (3/4) s_a s_a' + (nu_X - 1/4) conj(lam_a) lam_a' + (1/2)(<g_a|kappa_X> lam_a' + conj(lam_a) <kappa_X|g_a'>).
