# Referee verdicts: round5/eightplanes

Start: 2026-12-24 16:20:29 UTC. Deadline: 17:10:29 UTC (50 minutes).

Claims to verify: EP-TAIL (incl. R4-RK1-E8), EP-YGRAM, EP-KER, EP-COLROW, EP-PHASE, EP-DEGPHI, EP-LOC.
(EP-8 is a conjecture, not refereed.)

## 0. Setup (16:26 UTC)
Read CONTEXT2-5, NOTES.md of eightplanes, exclusions/13 (Lemma 3.68, 3.69, Thm 3.70, Section 7: Lemma 3.73-3.74,
Prop 3.75 = RK1-ID/RK1-CHAR, Thm 3.76 = RK1-8/GP8), round4/rank1/NOTES.md entry 8 (= R4-RK1-E8), RESULTS.md Thm 3.1.
Reran the attack scripts: check_tail.py (part 1 worst 2.6e-14, part 2 worst 9.1e-15), check_degphi.py (2.2e-15,
min slack -4.1e-15), check_local.py (4.1e-15): reproduced exactly as reported.
Cited results exist and say what is used: Thm 3.76(b)(1)-(4) (0<nu<1, Y_R = span(Pi_Y l, Pi_Y Pi_Z l), yh1 perp zh1,
tau_Y = <yh2|zh1> > 0, b conj(a) real), Prop 3.75(a)-(g) (kappa_Y = 0 for n_t = 8, edge, row, column formulas),
Lemma 3.59 (frame), Thm 3.1 (three rigid events in one context force >= 12 in each other context).

## 1. Referee scripts (16:29 UTC)
* ref_synth.py (independent construction from the normal form of Thm 3.76(b): l = e1, yh1 = sqrt(nuY) e1 + ..., zh1 perp
  yh1 forced by <w1|w2> = -sqrt(nuY nuZ/((1-nuY)(1-nuZ))), random complex otherwise; 30 models, d = 20, 21, 22,
  kappa in [0.095, 0.777], i.e. kappa != 0 throughout; complex event bases and real event bases): every operator / basis
  identity of EP-TAIL (i), (ii) (complex form, both real forms, the R4-RK1-E8 form (1-4nuY)A^2 + B^2 + 4 sqrt(nuY) A Phi),
  (iii), the frame form diag(9, Gamma), EP-YGRAM (operator and entrywise), EP-KER (Pi_A yh2 = 0, G conj(b) = 0,
  G conj(a) = sqrt(nuY) conj(lam), singular values 1, sqrt(nuY), 1/2 x8, sum phi conj(b) = kappa) and the operator part of
  EP-PHASE(c) (<t|E|t'> = conj(<l|t>)<l|t'> + <t|t'>/2 for t in Y_R, t' in Z_R): worst error 1.4e-14.
  nuY + kappa^2 <= 1 and 2 sqrt(nuY) kappa <= 1 (needed for Gamma >= 0) held in all models.
* ref_events.py (own code, rlz.py realizations; 7 realizations have a rank-one 10-context with n_t = 8 (tested), 12
  (A, X) cases; nu in {0, 1} and w = v2 - v1 = 0 in all, so kappa-analogue 0): edge formula (500), COL general form
  c(n-3-U) + (1-U)|phi|^2 = Re(conj(phi)<w|g>) (149), Lambda_N (s,phi) = (3s, <l|g>), DEGPHI identity and both
  positivity bounds (min slack -3.1e-15), ROW (120), KER rows for every sector vector q (370) and the v1-row (120),
  LOC general form (120), PHASE(b) general identity at the 154 Y-pairs with disjoint A-neighbourhoods, PHASE(c) at the
  16 uncovered Y-Z pairs (both forms), Y-Z edges never have a common A-neighbour (308): worst error 9.1e-15.
  PHASE(a): no D_X-edge occurs in any test case (as noted in Thm 3.76), so (a) has no event-level instance.

## VERDICT EP-TAIL (incl. R4-RK1-E8): CORRECT (16:30 UTC)
Re-derived every step. On R: P = 0, Pi_A = ll^*, Pi_Y = P_{Y_R}, Pi_Z = P_{Z_R} (R reduces all three; S_A cap R = Cl).
(i) h = l + sqrt(nuY) yh1 + sqrt(nuZ) zh1 - 3l/2; ||h||^2 = 1/4 + nuY + nuZ - nuY - nuZ = 1/4 (uses <l|yh1> = sqrt(nuY),
yh1 perp zh1). 2 Pi_Y h = -sqrt(nuY) yh1 + 2 sqrt(nuY) yh1 + 2 sqrt(nuZ) Pi_Y zh1 and Pi_Y zh1 = <yh1|zh1> yh1 +
<yh2|zh1> yh2 = tauY yh2. phi_y = 2<h|Pi_Y g_y> = <v2|g_y>; <l|g_y> = <Pi_Y l|g_y>; sum|phi|^2 = ||v2||^2 <= (2||h||)^2.
(ii) E g_y = E v (v = R-part), (Pi_A + Pi_Z - 1/2)^2 = Pi_A Pi_Z + Pi_Z Pi_A + 1/4; <Pi_A v|Pi_Z v> =
sqrt(nuY) conj(a) sqrt(nuZ) <zh1|v> = sqrt(nuY nuZ) tauY conj(a) b. Real forms by a = e^{i th} A, b = e^{i th} B
(Thm 3.76(b)(4)) and sqrt(nuY) A = Phi - kappa B. (iii) unit norm. Frame form: unit by 9c + u = 1 and
(a,b)^* Gamma (a,b) = u; sum = diag(9, Gamma) since (s, a, b) are coordinates of the orthonormal psi, yh1, yh2 in the ONB
(g_y). Gamma >= 0 because 2 sqrt(nuY) kappa <= nuY + kappa^2 <= 1 (not stated, true). Numerics: ref_synth.py, 1.4e-14,
kappa != 0. Remark: "Equivalently" in (iii) is loose: the frame form uses (ii) and orthonormality, not (iii) alone.
R4-RK1-E8 (round4/rank1 entry 8): its three formulas are (1) column 3c(1 - 3f_A) = Phi(sqrt(nuY) A - U Phi) = COL;
(2) 1 - 9c = (1 - 4nuY)A^2 + B^2 + 4 sqrt(nuY) A Phi = (ii) after substituting Phi (checked symbolically and in
ref_synth.py); (3) (sqrt(nuY) A - U Phi)^2 <= 9c min(fU, (1-f)(1-U)) = the two D-bounds of EP-DEGPHI (D = sqrt(nuY)A - U Phi).
All three correct.

## VERDICT EP-YGRAM: CORRECT (16:31 UTC)
Orthogonal reducing decomposition C psi + T_1..T_8 + R; on T_j, Pi_Y Pi_A Pi_Y = |<v_j|u_j>|^2 v_j v_j^* = v_j v_j^*/4,
and sum_j v_j v_j^* = Pi_Y - P - P_{Y_R} since S_Y = C psi + (Y-lines) + Y_R; on R, P_{Y_R} l l^* P_{Y_R} = nuY yh1 yh1^*.
Entry (y, y'): <g_y|Pi_A|g_y'> = sum_a conj(G_ay) G_ay', only common A-neighbours contribute; right side
(3/4)s s' + delta/4 + (nuY - 1/4) conj(a)a' - conj(b)b'/4. Checked: ref_synth.py (operator 4.4e-16, entrywise 7.8e-16,
kappa != 0), ref_events.py (general form at 154 disjoint-neighbourhood pairs, 3e-16).

## VERDICT EP-KER: CORRECT (16:32 UTC)
Pi_A yh2 = <l|yh2> l = 0 (Thm 3.76(b)(3)); yh2 = sum_y conj(b_y) g_y, so sum_y G_ay conj(b_y) = <g_a|yh2> = 0.
G G^* = (<g_a|Pi_Y|g_a'>) = matrix of Pi_A Pi_Y Pi_A on S_A = P + P_U/4 + nuY ll^* (Prop 3.75(a) with kappa_Y = 0,
Prop 3.75(g)), eigenvalues 1, 1/4 (x8), nuY > 0 (Thm 3.76(b)(1)): rank 10, kernel = C conj(b). Row forms: insert the
edge formula (Prop 3.75(b)); second row: sum_y G_ay conj(a_y) = <g_a|yh1> = <g_a|Pi_A yh1> = sqrt(nuY) conj(lam_a).
Real form: phi_y conj(b_y) = Phi_y B_y. Checked: ref_synth.py (6e-16, singular values 1.1e-15), ref_events.py (row
identities for every sector vector of the test cases, 9e-16). Remark: "Equivalently" covers only conj(b) in ker G; the
rank statement is extra (and proved).
