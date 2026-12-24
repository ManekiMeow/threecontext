# NOTES: direction eightplanes (eight common trine planes in (10,11,11))

Start: Thu Dec 24 13:35:16 UTC 2026
Deadline: Thu Dec 24 14:45:16 UTC 2026 (70 min)

## entry 0 (13:50 UTC) setup
Read CONTEXT2-5, exclusions/13 (3.52-3.72), round4/rank1/NOTES.md (RK1-ID, RK1-8, GP8), round4 verify:rank1 verdicts,
round2/d20/NOTES.md. Notation (eight common trine planes T_1..T_8 in (10,11,11), A the 10-context, Y, Z the 11-contexts):
R = (C psi + T)^perp = Cl + Y_R + Z_R, Pi_Y l = sqrt(nu_Y) yh1, Pi_Z l = sqrt(nu_Z) zh1, yh1 perp zh1,
Pi_Y zh1 = tau_Y yh2, Pi_Z yh1 = tau_Z zh2 (tau > 0), <yh2|zh2> = omega. Y-tail of y: a_y yh1 + b_y yh2, Z-tail of z:
p_z zh1 + q_z zh2. lam_a = <l|g_a>, r_a = lam_a/s_a, y_a = (3 s_a, lam_a) in C^2 (sum y_a y_a^* = diag(9,1)).

## entry 1 (16:00 UTC) PAUSE NOTE
The session was paused externally from about 13:50 to 15:55 UTC (no work done in between). Worked time before the pause:
15 minutes. Revised deadline (same 70-minute budget of working time): 16:50 UTC.

## entry 2 (16:05 UTC) exact tail calculus in the eight-plane (10,11,11) case (PROVED; checks: entry 3)
Setting of RK1-8: positive (10,11,11) realization, eight common trine planes, A the 10-context, l the A-tail, R = Cl + Y_R + Z_R.
Phases (RK1-8(d),(e)): g_y = s_y psi + t_y + e^{i th_y}(A_y yh1 + B_y yh2), A_y, B_y real; Phi_y := e^{-i th_y} phi_y.
kappa := 2 sqrt(nu_Z) tau_Y > 0.  Facts (each a two-line computation from E_R = ll^* + P_{Y_R} + P_{Z_R} - 3/2):
 (E1) h = El = -l/2 + sqrt(nu_Y) yh1 + sqrt(nu_Z) zh1;  v2^Y = 2 Pi_Y h = sqrt(nu_Y) yh1 + kappa yh2;
      Phi_y = sqrt(nu_Y) A_y + kappa B_y;  <l|g_y> = e^{i th_y} sqrt(nu_Y) A_y;  sum_y Phi_y^2 = nu_Y + kappa^2 <= 1.
 (E2) u_y := 1 - 9c_y = A_y^2 + B_y^2 + 4 sqrt(nu_Y) kappa A_y B_y   (4||Ev||^2 = ||v||^2 + 8 Re<Pi_A v|Pi_Z v>, v in Y_R)
      (= round4/rank1 entry 8; equivalently u_y = A_y^2 + (1 - 4 kappa^2) B_y^2 + 4 kappa B_y Phi_y.)
 (E3) ||t_y||^2 = 1 - c_y - A_y^2 - B_y^2 (trine part of a Y-event).
 (E4) Y-SIDE GRAM IDENTITY: Pi_Y Pi_A Pi_Y = P + (Pi_Y - P - P_{Y_R})/4 + nu_Y yh1 yh1^*, so for y != y' in Y
      sum_{a in N_A(y) cap N_A(y')} conj(G_ay) G_ay' = (3/4) s_y s_y' + (nu_Y - 1/4) conj(a_y) a_y' - (1/4) conj(b_y) b_y'
      (a_y = <yh1|g_y>, b_y = <yh2|g_y>).  Proof: Pi_A = ll^* on R, Pi_A v_j = -u_j/2 on the trine Y-lines; Pi_Y l = sqrt(nu_Y) yh1.
 (E5) KERNEL: G_AY (10 x 11, entries <g_a|g_y>) has kernel exactly C conj(b) (Pi_A yh2 = 0; rank G_AY = 10 since its
      singular values are 1, sqrt(nu_Y), 1/2 (x8)).  Row form: for every a, with N = N_Y(a),
      3 s_a sum_N s_y conj(b_y) + conj(lam_a) sum_N phi_y conj(b_y) = 0,   3 s_a sum_N s_y conj(a_y) + conj(lam_a) sum_N phi_y conj(a_y) = sqrt(nu_Y) conj(lam_a).
 (E6) CLEAN COLUMN / ROW IDENTITIES (9 f_A(y) = n_y - U_y, n_y = |N_A(y)|, U_y = sum_{N_A(y)} u_a; 9 f_Y(a) = m_a - U^Y_a):
      COL:  c_y (n_y - 3 - U_y) + (1 - U_y) Phi_y^2 = kappa B_y Phi_y        (y in Y)
      ROW:  c_a (m_a - 3 - U^Y_a) = u_a (sum_{y in N_Y(a)} Phi_y^2 - nu_Y)  (a in A)
      Consequences: B_y Phi_y <= 0 => n_y <= 3;  n_y >= 4 => kappa B_y Phi_y >= c_y(n_y - 3 - U_y) + (1-U_y) Phi_y^2 > 0;
      sum_y B_y Phi_y = kappa (so some Y-event has B Phi > 0: Lemma T's sign argument genuinely fails).
