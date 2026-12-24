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

## VERDICT EP-TAIL (incl. R4-RK1-E8): CORRECT (16:29 UTC)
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

## VERDICT EP-YGRAM: CORRECT (16:29 UTC)
Orthogonal reducing decomposition C psi + T_1..T_8 + R; on T_j, Pi_Y Pi_A Pi_Y = |<v_j|u_j>|^2 v_j v_j^* = v_j v_j^*/4,
and sum_j v_j v_j^* = Pi_Y - P - P_{Y_R} since S_Y = C psi + (Y-lines) + Y_R; on R, P_{Y_R} l l^* P_{Y_R} = nuY yh1 yh1^*.
Entry (y, y'): <g_y|Pi_A|g_y'> = sum_a conj(G_ay) G_ay', only common A-neighbours contribute; right side
(3/4)s s' + delta/4 + (nuY - 1/4) conj(a)a' - conj(b)b'/4. Checked: ref_synth.py (operator 4.4e-16, entrywise 7.8e-16,
kappa != 0), ref_events.py (general form at 154 disjoint-neighbourhood pairs, 3e-16).

## VERDICT EP-KER: CORRECT (16:29 UTC)
Pi_A yh2 = <l|yh2> l = 0 (Thm 3.76(b)(3)); yh2 = sum_y conj(b_y) g_y, so sum_y G_ay conj(b_y) = <g_a|yh2> = 0.
G G^* = (<g_a|Pi_Y|g_a'>) = matrix of Pi_A Pi_Y Pi_A on S_A = P + P_U/4 + nuY ll^* (Prop 3.75(a) with kappa_Y = 0,
Prop 3.75(g)), eigenvalues 1, 1/4 (x8), nuY > 0 (Thm 3.76(b)(1)): rank 10, kernel = C conj(b). Row forms: insert the
edge formula (Prop 3.75(b)); second row: sum_y G_ay conj(a_y) = <g_a|yh1> = <g_a|Pi_A yh1> = sqrt(nuY) conj(lam_a).
Real form: phi_y conj(b_y) = Phi_y B_y. Checked: ref_synth.py (6e-16, singular values 1.1e-15), ref_events.py (row
identities for every sector vector of the test cases, 9e-16). Remark: "Equivalently" covers only conj(b) in ker G; the
rank statement is extra (and proved).

## 2. ref_algebra.py (16:31 UTC)
sympy (nu > 0, kappa, A, B, U, theta real): with phi = e^{i th}(sqrt(nu)A + kappa B), <l|g> = e^{i th} sqrt(nu) A,
<w|g> = e^{i th} kappa B: general column |phi|^2 U - Re(conj(phi)<v1|g>) = kappa B Phi - (1-U)Phi^2 (TRUE);
Re(conj(phi)<w|g>) = kappa B Phi (TRUE); the three u-forms coincide (TRUE); <l|g> - U phi = e^{i th} D with
D = (1-U)Phi - kappa B = sqrt(nu)A - U Phi (TRUE); -Phi D = kappa B Phi - (1-U)Phi^2 (TRUE).
psi(n) exact (critical points + 2e6-point grid): psi(4) = 0 (inf at U -> 1), psi(5) = 1 (U = 1/2), psi(6) = 49/15
(U = 3/8), psi(7) = 25/3 (U = 1/4), psi(8) = 24 (U = 1/5; crossing value 169/7 is larger), and psi(9) = 120 (U = 6/11).

## VERDICT EP-COLROW: FIXABLE-GAP (interpretive clause of (c) only) (16:31 UTC)
COL: Prop 3.75(d) (kappa_Y = 0), conj(phi)<v1|g> = Phi sqrt(nuY) A = Phi(Phi - kappa B), 9f_A(y) = n - U: correct.
ROW: Prop 3.75(c) with kappa_Y = 0, |lam_a|^2 = u_a, 9f_Y(a) = m - U^Y: correct. (a): B Phi <= 0 gives
c(n - 3 - U) <= 0, so n <= 3 + U <= 4, and n = 4 forces U = 1, i.e. six rigid events in A, against Thm 3.1 (three
rigid events in A force >= 12 events in Y): correct. (b): n >= 5 gives n - 3 - U >= 1; n = 4 needs U < 1 (as in (a)):
correct (the ">=" is in fact "="). (c): sum_y phi_y conj(b_y) = <v2|Pi_Y yh2> = <v2|yh2> = kappa > 0, so Y_+ is non-empty:
correct. GAP: the appended conclusion "the sign step of Lemma 3.68 cannot hold for all Y-events" (also in the summary
and dead end 2) does not follow. The sign step of Lemma 3.68 (step 3) is the column sign 3c_y(1 - 3f_A(y)) >= 0, here
(1 - U_y)Phi_y^2 >= kappa B_y Phi_y, i.e. Phi_y D_y >= 0. B_y Phi_y <= 0 is only a SUFFICIENT condition for it; Y_+ != empty
says nothing about whether Phi_y D_y < 0 for some y (sum_y Phi_y D_y = sum_y (1 - U_y)Phi_y^2 - kappa^2 has no forced sign).
So the route "column sign f_A(y) <= 1/3 for all y => (H1)" is NOT refuted; only its sufficient condition B Phi <= 0 is.
Corrected (c): "sum_y B_y Phi_y = kappa > 0, so Y_+ = {y : B_y Phi_y > 0} is non-empty; hence the sufficient condition
B_y Phi_y <= 0 of (a) fails for some Y-event. (Whether the column sign f_A(y) <= 1/3, equivalently Phi_y D_y >= 0 with
D_y = (1 - U_y)Phi_y - kappa B_y, or the degree bound n_y <= 3 fails for some y is not decided.)"
Numerics: general COL/ROW on 12 realization cases (ref_events.py, 9.1e-15), kappa-substitution symbolic (ref_algebra.py).

## VERDICT EP-PHASE: CORRECT (notation to fix in (c)) (16:31 UTC)
(a) (T2)-entry at a pair without common X-neighbour: (3/4)s s' + (nu_X - 1/4) conj(lam)lam' = 0 (Prop 3.75(f) with
kappa_X = 0); s s' > 0 forces nu_X != 1/4, lam, lam' != 0, conj(r)r' = -3/(4nu_X - 1) real, so arg r constant mod pi along
paths of D_Y u D_Z. (b) EP-YGRAM at an empty left side; conj(a_y)a_y' = e^{i(th'-th)} A A', conj(b_y)b_y' = e^{i(th'-th)}B B';
real positive (3/4)s s' forces the bracket != 0 and the phase factor = +-1. (c) triangle-freeness; <g_y|F|g_z> = 0 for a
non-edge with no common A-neighbour, F = 3/2 + (3/2)P + E gives <g_y|E|g_z> = -(3/2)s_y s_z; on R,
E = ll^* + P_{Y_R} + P_{Z_R} - 3/2 gives conj(<l|t_y>)<l|t_z> + <t_y|t_z>/2. Checked: ref_synth.py (operator part, 5e-15),
ref_events.py (16 uncovered Y-Z pairs, both forms, 2e-17; 154 disjoint Y-pairs, 3e-16; (a) has no test instance).
NOTATION: in (c) t_y must be the R-component P_R g_y = a_y yh1 + b_y yh2 (and t_z = P_R g_z). In EP-TAIL t_y denotes the
trine part, for which E t_y = 0 and (c) would be false. Corrected wording of (c): "... satisfies
<g_y|E|g_z> = conj(<l|g_y>)<l|g_z> + <P_R g_y|P_R g_z>/2 = -(3/2) s_y s_z."

## VERDICT EP-DEGPHI: CORRECT (16:32 UTC)
y_a = (3s_a, lam_a), sum_A y_a y_a^* = diag(9,1) (sum s lam = <l|psi> = 0, sum |lam|^2 = 1); edge formula
G_ay = y_a^*(s_y, phi_y) on N = N_A(y), so Lambda_N(s_y, phi_y) = sum_a y_a G_ay = (3<psi|Pi_A g_y>, <l|Pi_A g_y>) =
(3s_y, <l|g_y>). Second row: 3 s_y sig = <l|g_y> - U phi_y = e^{i th}D_y (symbolic check). First row times s_y:
9f c + D Phi = 3c, i.e. c(n - 3 - U) = -Phi D (= COL). Lambda_N >= 0 and diag(9,1) - Lambda_N = sum_{a notin N} y_a y_a^* >= 0
give |sig|^2 <= fU, (1-f)(1-U); with 9|sig|^2 c = D^2 and 9f = n - U the two bounds follow. n >= 4 gives n - 3 - U > 0
(U = 1 would leave 10 - n >= 3 rigid A-events for n <= 7; for n >= 8 automatic), so Phi D != 0 and the bound on Phi^2.
psi values confirmed exactly (ref_algebra.py; monotonicity of both branches on each side of the crossing also checked
via log-derivatives for n = 5..8). Final sum: sum_{n_y>=5} psi c <= sum Phi^2 = nuY + kappa^2 <= 1.
Numerics: ref_events.py (Lambda_N relation 4.4e-15, DEGPHI identity 1.8e-15, both slacks >= -3.1e-15).
Remark (completeness, not an error): psi(n) is listed only for n <= 8; with the definition of the proof
(min over U in [0,1)) psi(9) = 120 (at U = 6/11), and n_y = 10 is impossible (N = A gives 9s_y = 3s_y). So the final
sum holds as stated for all n_y >= 5 with psi(9) = 120.

## VERDICT EP-LOC: CORRECT (16:32 UTC)
Sum COL over y in N = N_Y(a): sum_N c_y n_y = sum_{a''} c(N cap N_Y(a'')) = f_Y(a) + sum_{a' != a} c(C_aa');
sum_N c_y U_y = u_a f_Y(a) + sum_{a' != a} u_a' c(C_aa'); 1 - u_a' = 9c_a'. Gives exactly the displayed identity.
Second identity = EP-KER real form. AG(2,3) remark: 9 * 8 * (1/9)(1/12) - 2/3 = 0 (an evaluation of the right side with
nine events, as stated; not a 10-event instance). Numerics: general form (left side Re sum_N conj(phi)<w|g>) on the
120 rows of the 12 test cases, 4.1e-15 (ref_events.py); kappa-substitution symbolic (ref_algebra.py).

## EP-8 (conjecture; not refereed as a proof): UNVERIFIABLE (16:32 UTC)
The reduction text contains one inaccurate statement worth recording: "What is missing is an exclusion of isolated
vertices of D_Y and D_Z" (also next idea 1: "the only obstruction to the connectivity step"). Thm 3.76(c) needs D_X
CONNECTED (step 6 of Lemma 3.68 uses one phase / one bipartition on all of A); excluding isolated vertices does not give
connectivity, and step 5's exclusion of components of size 2..5 used (H1)/(H2), which are not available here (EP-COLROW:
degree-4 Y-events allowed on Y_+; ROW gives no sign for m_a either). Correct form: "what is missing is that D_Y or D_Z is
connected (equivalently: exclude every proper component, isolated vertices being one case)". The other reduction
statements (D_Y, D_Z disconnected by Thm 3.76(c); n_y >= 4 only on Y_+, by EP-COLROW(a)) are correct.
Side check of next idea 1: for rigid a, (T2) at (a, a') gives 3s_a' c(C_aa') + conj(lam_a') T_C = s_a'/4, i.e.
c(C_aa') = 1/12 - conj(r_a') T_C/3 (real), as stated.

## 3. Extra checks (16:33 UTC)
* The attack's own synthetic models (check_tail.py part 1) also have kappa != 0 (0.14 .. 0.71; nuY 0.05 .. 0.73).
* Referee side remark (not claimed by the attack, proof complete): in H8 every Y-event has Phi_y != 0 and D_y != 0.
  If Phi_y D_y = 0, COL/DEGPHI give c_y(n_y - 3 - U_y) = 0, so (n_y, U_y) = (3, 0) (three rigid A-neighbours) or (4, 1)
  (six rigid A-events), both against Thm 3.1. Likewise ROW for a rigid a gives m_a = 3 + U^Y_a, so m_a = 4, U^Y_a = 1
  (m_a = 5 would need U^Y_a = 2, leaving six rigid Y-events, against Cor 3.2).

## SUMMARY TABLE (preliminary, 16:33 UTC)
| claim | verdict | note |
|---|---|---|
| EP-TAIL | correct | re-derived; synthetic kappa != 0 (ref_synth.py 1.4e-14); "Equivalently" in (iii) loose |
| R4-RK1-E8 | correct | its three formulas = EP-TAIL(ii) (sympy), COL, DEGPHI D-bounds |
| EP-YGRAM | correct | operator + entrywise; 154 disjoint pairs in test realizations |
| EP-KER | correct | rank via Prop 3.75(a) spectrum; rows checked for all sector vectors |
| EP-COLROW | fixable-gap | COL, ROW, (a), (b), Y_+ != empty correct; "sign step of Lemma 3.68 cannot hold" does not follow |
| EP-PHASE | correct | (c): t must be the R-component P_R g (not EP-TAIL's trine part) |
| EP-DEGPHI | correct | psi values exact; add psi(9) = 120, n_y = 10 impossible |
| EP-LOC | correct | summed COL; general form 4.1e-15 |
| EP-8 | unverifiable | conjecture; "only isolated vertices missing" is inaccurate (connectivity needed) |

## Other remarks on the report (not claims; for later rounds) (16:34 UTC)
* Dead end 2 ("a sign for (H1) from the column formula: impossible for all Y-events") is overstated for the reason given
  under EP-COLROW: only the sufficient condition B_y Phi_y <= 0 is refuted, not the column sign Phi_y D_y >= 0.
* Dead end 5's "no local sign argument can exclude isolated vertices" is a heuristic (AG(2,3) is a 9-event context, not
  an H8 instance), not a proof.
* Next idea 1's formula c(C_aa') = 1/12 - r_a' conj(T_C)/3 for rigid a checked (follows from (T2) at (a, a')).

## FINAL SUMMARY TABLE (16:34 UTC)
| claim | verdict | note |
|---|---|---|
| EP-TAIL | correct | every step re-derived; synthetic models with kappa != 0 (1.4e-14); "Equivalently" in (iii) loose; Gamma >= 0 by AM-GM |
| R4-RK1-E8 | correct | column = COL, Lemma 1.1 form = EP-TAIL(ii) (sympy), C^2 positivity = DEGPHI bounds |
| EP-YGRAM | correct | operator + entrywise; 154 disjoint-neighbourhood pairs in test realizations (3e-16) |
| EP-KER | correct | spectrum of Pi_A Pi_Y Pi_A (Prop 3.75(a)); rows for all sector vectors (9e-16) |
| EP-COLROW | fixable-gap | COL, ROW, (a), (b), Y_+ non-empty correct; clause "the sign step of Lemma 3.68 cannot hold for all Y-events" unproven |
| EP-PHASE | correct | in (c) t = R-component P_R g (clash with EP-TAIL's t_y = trine part) |
| EP-DEGPHI | correct | psi(4..8) exact; complete with psi(9) = 120, n_y = 10 impossible |
| EP-LOC | correct | summed COL; general form 4.1e-15 |
| EP-8 | unverifiable | conjecture; "only isolated vertices missing" should read "D_Y or D_Z connected" |
Scripts: ref_synth.py, ref_events.py, ref_algebra.py (this folder). Attack scripts rerun: all numbers reproduced.
