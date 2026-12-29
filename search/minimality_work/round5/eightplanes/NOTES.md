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

## entry 3 (16:11 UTC) NUMERICAL CHECKS of entry 2: check_tail.py (all pass)
Part 1: 12 synthetic subspace models psi + 8 trines + tail R of dim 3, 4, 5 (d = 20, 21, 22; d = 20 with a common line
q of Y_R, Z_R), l, Y_R, Z_R random complex with <l|Pi_Y Pi_Z|l> = 0 solved numerically, random orthonormal event bases
with positive psi-overlaps (NOT GHZ realizations): E1 (h, v2, phi, <l|g_y>, sum|phi|^2, nu_Y + kappa^2 <= 1), E2 (as the
operator identity 4||E t||^2 = |a|^2 + |b|^2 + 4 sqrt(nu_Y) kappa Re(conj(a) b) on Y_R), E4 (operator identity), E5
(Pi_A yh2 = 0, G_AY conj(b) = 0, singular values 1, sqrt(nu_Y), 1/2 x8): worst error 2.6e-14.
Part 2: the 12 (rank-one 10-context, other context) cases of the rlz.py test realizations (point blow-ups, complex
point-C blow-up, degenerate ones, point split, point-C + B-line split; there |X| in {12,13}, nu in {0,1}, kappa = 0):
general forms of E4 (<g_y|Pi_A|g_y'> = delta/4 + (3/4)s s' - <g_y|P_{X_R}|g_y'>/4 + <g_y|l><l|g_y'>), E5 (sector vectors
span ker G_AX), COL (c_x(n_x - 3 - U_x) = |phi_x|^2 U_x - Re<v2|g_x><g_x|v1>) and ROW: worst error 9.1e-15.
The kappa-terms of COL/ROW have no event-level instance (no realization with eight planes and 0 < nu < 1 is known).

## entry 4 (16:20 UTC) phase rigidity, degree-Phi lemma, and why the covering route is weak (PROVED / DEAD END)
PH (phase rigidity; PROVED).
 (a) [A-side; the edge step of GP8] a != a' with N_X(a) cap N_X(a') empty (X in {Y,Z}) => nu_X != 1/4, r_a, r_a' != 0,
     conj(r_a) r_a' = -K_X, K_X = 3/(4 nu_X - 1).  So arg r is constant mod pi on every component of D_Y u D_Z.
 (b) [Y-side; NEW] y != y' in Y with N_A(y) cap N_A(y') empty => (3/4) s_y s_y' + (nu_Y - 1/4) conj(a_y) a_y' - (1/4) conj(b_y) b_y' = 0,
     i.e. (real forms) e^{i(th_y' - th_y)} = +-1 and (nu_Y - 1/4) A_y A_y' - B_y B_y'/4 = -+(3/4) s_y s_y' (!= 0).
     So on every component of the graph D^A_Y on Y (disjoint A-neighbourhoods) the Y-tails are real multiples of ONE
     phase.  Same for Z (nu_Z, tails (P_z, Q_z) along zh1, zh2).  Proof: (E4) at an entry whose left side is an empty sum.
 (c) Every Y-Z EDGE (y,z) has N_A(y) cap N_A(z) empty (triangle-free), and a Y-Z NON-edge with N_A(y) cap N_A(z) empty
     has <E t_y|t_z> = -(3/2) s_y s_z, t = tails (<g_y|F|g_z> = <g_y|Pi_A|g_z> = 0), where
     <E t_y|t_z> = conj(<l|g_y>)<l|g_z> + <t_y|t_z>/2.
DEG-PHI (PROVED).  For y in Y put n = n_y, U = U_y, D_y := (1 - U)Phi_y - kappa B_y.  Then
   c_y (n - 3 - U) = -Phi_y D_y,   D_y^2 <= c_y (n - U) U,   D_y^2 <= c_y (9 - n + U)(1 - U).
 Proof: Lambda_N := sum_{a in N_A(y)} y_a y_a^* (y_a = (3 s_a, lam_a)) satisfies Lambda_N (s_y, phi_y) = (3 s_y, <l|g_y>) (edge
 formula; expand psi and l in A), Lambda_N = [[9f, 3 conj(sig)], [3 sig, U]], sig = sum_N s_a lam_a = e^{i th_y} D_y/(3 s_y)
 (second row), 9f = n - U; the first row gives the column formula (= COL); 0 <= Lambda_N <= diag(9,1) gives |sig|^2 <= fU
 and |sig|^2 <= (1-f)(1-U).  Hence for n >= 4 (then n - 3 - U > 0: U = 1 with n <= 7 would leave >= 3 rigid A-events):
   Phi_y^2 >= c_y (n - 3 - U)^2 / min{(n - U)U, (9 - n + U)(1 - U)} >= psi(n) c_y,
 psi(4) = 0 (no uniform bound: U -> 1), psi(5) = 1 (at U = 1/2), psi(6) = 49/15, psi(7) = 25/3, psi(8) = 24 (minima over
 U in [0,1), the first three at U = (9-n)/8; checked on a grid of 2e6 points).  So sum_{n_y >= 5} psi(n_y) c_y <= nu_Y + kappa^2 <= 1.
NO SIGN FOR (H1) (PROVED, a dead end for Lemma T's route).  sum_y B_y Phi_y = <v2|yh2> = kappa > 0, so the set
 Y_+ = {y : B_y Phi_y > 0} is non-empty; by COL only events of Y_+ can have n_y >= 4, and every y in Y_+ may (as far as
 COL, DEG-PHI and Lemma 1.1 go) have n_y = 4.
COVERING ROUTE IS WEAK (DEAD END, combinatorial remark).  D_Y disconnected only needs one A-event a whose Y-neighbours
 cover A (then a is isolated in D_Y): e.g. m_a = 3 and three Y-neighbours of A-degree 4 meeting only in a.  Nothing proved
 so far excludes three degree-4 events in Y_+.  More generally sum_y c_y n_y = 3 + sum_y c_y U_y + kappa^2 - sum_y (1-U_y) Phi_y^2
 (sum of COL), and sum_y c_y U_y = sum_a u_a f_Y(a) ~ 1/3: average A-degree of Y-events about 10/3, so a c-weighted third of
 Y can have degree 4.  To exploit disconnectedness one must exclude isolated vertices of D_Y and D_Z, i.e. A-events
 whose Y- (Z-) neighbours cover all of A.
 Check (check_degphi.py): on the 12 rank-one cases of the test realizations, 3 s_y sig = <l|g_y> - U_y phi_y, COL in the
 form c(n - 3 - U) = -Re(conj(phi)(<l|g> - U phi)) and 9f = n - U hold to 2.2e-15; both positivity slacks >= -4e-15
 (attained with equality in some cases).

# FINAL REPORT (direction eightplanes; 16:30 UTC, revised deadline 16:50 UTC after the external pause)
SUMMARY.  Target (exclude eight common trine planes in (10,11,11), d = 20, 21, 22) NOT reached; the case stays open.
Proved (all for a positive (10,11,11) realization with eight common trine planes, A the 10-context, notation of RK1-8):
 * EP-TAIL: exact tail calculus: h = -l/2 + sqrt(nu_Y) yh1 + sqrt(nu_Z) zh1, v2^Y = sqrt(nu_Y) yh1 + kappa yh2,
   Phi_y = sqrt(nu_Y) A_y + kappa B_y, u_y = A_y^2 + B_y^2 + 4 sqrt(nu_Y) kappa A_y B_y, kappa = 2 sqrt(nu_Z) tau_Y, nu_Y + kappa^2 <= 1.
 * EP-YGRAM: Y-side Gram identity Pi_Y Pi_A Pi_Y = P + (Pi_Y - P - P_{Y_R})/4 + nu_Y yh1 yh1^* (common-A-neighbourhood sums
   of Y-pairs are explicit in the tail coordinates).
 * EP-KER: ker G_AY = C conj(b) (the Y-sector coordinates), with two exact neighbourhood identities per A-event.
 * EP-COLROW: c_y(n_y - 3 - U_y) + (1 - U_y)Phi_y^2 = kappa B_y Phi_y and c_a(m_a - 3 - U^Y_a) = u_a(sum_{N_Y(a)} Phi^2 - nu_Y);
   B_y Phi_y <= 0 => n_y <= 3; but sum_y B_y Phi_y = kappa > 0 (no global sign: Lemma 3.68's degree route is blocked).
 * EP-PHASE: phases are rigid along disjoint-neighbourhood graphs on A (r_a) and on Y, Z (tails); Y-Z edges and
   Y-Z uncovered pairs give exact tail identities.
 * EP-DEGPHI: n_y >= 5 => Phi_y^2 >= c_y (>= 49/15 c_y for n_y >= 6, 25/3 for 7, 24 for 8), from 2x2 frame positivity.
Open: the exclusion itself.  The covering route via disconnected D_Y, D_Z is weak (one A-event with three degree-4
Y-neighbours already makes D_Y disconnected, and degree-4 Y-events are allowed exactly on Y_+ = {B_y Phi_y > 0}).
FILES: NOTES.md, check_tail.py, check_degphi.py (this folder).
CLAIM IDS: EP-TAIL (incl. R4-RK1-E8, the re-derived reduced column formula of round4/rank1 entry 8), EP-YGRAM, EP-KER,
 EP-COLROW, EP-PHASE, EP-DEGPHI (PROVED; checks check_tail.py, check_degphi.py); EP-8 (the exclusion: CONJECTURE, open).
DEAD ENDS: (1) covering via disconnected D_Y/D_Z without degree bounds (an isolated D_Y-vertex needs only three
 degree-4 Y-neighbours); (2) a sign for Lemma 3.68's (H1) from COL (sum_y B_y Phi_y = kappa > 0); (3) the sector bounds
 |<yh2|g_z>|^2 <= u_z, |<zh2|g_y>|^2 <= u_y are identities of the tail geometry (<q|v> = 2<q|Ev> for sector vectors q),
 no event-level content; (4) 2x2 frame positivity bounds degrees only through sum Phi^2 <= 1 (EP-DEGPHI), too weak;
 (5) summed COL/ROW identities are consistency identities.
NEXT IDEAS: (1) exclude isolated vertices of D_Y and D_Z (an A-event whose Y-neighbours cover A) -- the only obstruction
 to Lemma 3.68's connectivity step; use EP-YGRAM for the Y-pairs inside N_Y(a) and EP-KER for N_Y(a);
 (2) Y-side GP8: on components of D^A_Y the tails are real (EP-PHASE); prove D^A_Y connected (Y-events of degree <= 3
 are plentiful: only Y_+ can have degree 4) and combine with EP-KER to make the whole A-Y block real; then a real
 two-frame problem (A in C^2 with diag(9,1), Y in C^3 with diag(9, Gamma));
 (3) d = 20: basis property (any 20 of the 21 vectors of A u Y form a basis), so g_z lies in a space of dimension
 |N_A(z)| + |N_Y(z)| - 1; with Z_R inside span(l, Y_R) this is a finite incidence problem with few tail parameters
 (g, x_2 after Theorem 3.70); (4) Y-Z uncovered pairs (EP-PHASE(c)) as exact tail constraints.

## entry 5 (16:20 UTC) local identity at an A-event (PROVED; check_local.py) and the AG(2,3) balance (remark)
LOC.  For every a in A, with N = N_Y(a), C_aa' = N cap N_Y(a'), W_a = sum_{y in N} B_y Phi_y:
   kappa W_a = 9 sum_{a' != a} c_a' c(C_aa') - (2 + u_a) f_Y(a) + sum_{y in N} (1 - U_y) Phi_y^2,
 and (EP-KER) 3 s_a sum_{y in N} s_y e^{-i th_y} B_y = -conj(lam_a) W_a.
 Proof: sum COL over y in N; sum_{y in N} c_y n_y = f_Y(a) + sum_{a' != a} c(C_aa'), sum_{y in N} c_y U_y =
 u_a f_Y(a) + sum_{a' != a} u_a' c(C_aa'), and 1 - u_a' = 9 c_a'.  Check: 12 rank-one cases of the test realizations
 (kappa = 0, then the left side is 0): error 4.1e-15.
REMARK (why isolated D_Y-vertices are natural).  In the rigid AG(2,3) model (nine events of probability 1/9, every pair
 of them with common neighbour mass 1/12, f = 1/3, Phi = 0) the right side is 9*8*(1/9)(1/12) - 2/3 = 0: LOC has no slack
 there although every vertex is isolated in D_Y.  So excluding isolated vertices must use |Y| = 11 quantitatively (a
 robust form of Lemma 3.54's count, which needs exact masses 1/12; here A has at most two rigid events and the common
 masses are c(C_aa') = 1/12 - r_a' conj(T_C)/3 for rigid a, T_C = sum_C s_y phi_y), not a local sign.
Final claim list (supersedes the list above): EP-TAIL, EP-YGRAM, EP-KER, EP-COLROW (with R4-RK1-E8), EP-PHASE, EP-DEGPHI,
EP-LOC (PROVED); EP-8 (CONJECTURE, open).  Files: NOTES.md, check_tail.py, check_degphi.py, check_local.py.
(16:22 UTC) report returned.
