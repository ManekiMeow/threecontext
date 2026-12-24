# round3/dim19 NOTES (running log; newest entries at the bottom)

Direction: DIMENSION 19 BY POINTWISE LINEAR ALGEBRA (continuation of round2/dim19/NOTES.md, entries 0-3 there
are referred to as R2-0 .. R2-3). Target: no realization in d = 19 (contexts (10,10,10)) or strong new constraints.

## entry 0: setup
Read CONTEXT2.md, CONTEXT3.md, exclusions/13 (full), round2/dim19/NOTES.md, exclusions/01, 02, 03, 06,
RESULTS.md sec 3. Working folder created. Scripts: small, OMP_NUM_THREADS=1.

## entry 1: d = 19 coordinates and first observations (status in brackets)
Notation: pair (X,Y) of 10-contexts in d = 19: C^19 = C psi (+) sum_j span(u_j, v_j) (nine blocks, <u_j|v_j> = k_j in (0,1)),
O_XY = U_X diag(1,k) U_Y^* (U_X = [s_X, e_1..e_9] unitary). For w in the third context W: p_w = |N_X(w)|, q_w = |N_Y(w)|.
* O1 [proved, d=19]: O_XY invertible, so a p x q zero block needs p + q <= 10; hence p_w + q_w <= 10 for every w,
  dim V_w = p_w + q_w - 1 <= 9 (V_w = orthogonal complement of the non-neighbours in X u Y).
* O2 [proved, any d]: for w in W: 1 >= ||Pi_X g_w||^2 + ||Pi_Y g_w||^2 + ||Pi_Y Pi_X g_w||^2.
  Proof: g_w - Pi_X g_w is orthogonal to S_X, so ||g_w - Pi_X g_w||^2 >= ||Pi_Y g_w - Pi_Y Pi_X g_w||^2, and
  Pi_Y g_w (in span N_Y(w)) is orthogonal to Pi_Y Pi_X g_w (in span(Y \ N_Y(w)), since O_XY[N_X(w),N_Y(w)] = 0).
  In d = 19 the exact form is 1 = c_w + sum_j (|a_j|^2 + |b_j|^2 - 2 k_j Re(conj(a_j) b_j))/(1 - k_j^2),
  a_j = <u_j|g_w>, b_j = <v_j|g_w>, together with the complex triangle condition c_w + sum_j k_j conj(a_j) b_j = 0.
* O3 [proved, any d; numerically checked, cyc_eigs.py]: X_A = O_AB O_BC O_CA (matrix of Pi_A Pi_B Pi_C on S_A) has zero
  diagonal, X_A s = s, and on A' it is the compression K_A of B'C'. Its Hermitian part is (A'E^2A' - A'/4)/2, so
  W(K_A) lies in the strip -1/8 <= Re z <= (||E Pi_A||^2 - 1/4)/2, which is <= 0 when |A| = 10 (||E Pi_A||_F^2 = 1/4).
  So the nine non-trivial eigenvalues zeta of X_A satisfy Re zeta in [-1/8, 0], sum zeta = -1. (Trace-level; only a
  repackaging of GF: Herm(X_A) = T/2 with T_aa' = <g_a|Pi_B Pi_C + Pi_C Pi_B|g_a'> = y_a^* y_a' / 4.)
  Checked on all 7 realizations: min Re = -0.125 exactly for blow-ups/H33, (10,11,29) 10-context: Re in [-0.1198,-0.1024].
* Degree-1 events (N_B(a) = {b}): <g_a|g_b> = s_a/s_b, Pi_B g_a = (s_a/s_b) g_b, A'g_a = (s_a/s_b) (Pi_B|_{A'})^{-1} B'g_b;
  c_a <= c_b, and (edge formula + ||E g_b||^2 = (1-9c_b)/4) c_a <= c_b (1-9c_b)/(1-3c_b)^2 <= 1/24. [proved, any d for the
  last bound? -- the edge-formula bound uses only the edge formula, any d.]
* No example has a cross-degree 1 (degtypes.py): minimum cross degree is 2, attained only next to large contexts.
