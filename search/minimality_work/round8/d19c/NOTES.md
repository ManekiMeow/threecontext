# d19c NOTES (round 8): dimension 19, rank-independent constraints and degree one

START: Fri Dec 25 12:03:42 UTC 2026
DEADLINE: Fri Dec 25 13:33:42 UTC 2026 (90 minutes working time)

## Log
- 12:03 started; reading CONTEXT2-8, exclusions/13 statements 3.52-3.104, round7 d19b notes.
- 12:03-12:14 read CONTEXT2-8, exclusions/13 (3.53, 3.73, 3.82-3.83, 3.89-3.94, 3.100, Section 9), round7/d19b
  NOTES + verify-d19b VERDICTS (KF19, DEG1-KF, DEG1-LINE, PRIOR-COLID, DEG1-COL, DEG1-NB all verified).
- 12:44 final report written (section FINAL REPORT); added dual-integrality remark to dead ends.
- 12:48 final report revised (UNC-COUNT added, table updated).
- 12:50 entry 7 (richer local SDPs: no gain); final report updated; STOP exploring, report returned.

## entry 1 (12:14): idea (1) is provably blocked by the projection model (to be checked numerically)
Claim (DEAD END, with proof): every inequality obtained by combining KF19 (any T), Lemma 3.73(d), Prop 3.100(d),
sigma_XY >= 0, Lemma 1.1, sum_X u = 1, tr(A'B'C') = -1 and the moment identity is satisfied by the projection model
of exclusions/03 (d = 19, nine copies of one real line triple beta, gamma (<beta|gamma> = 1/3), alpha || beta - gamma;
all c = 1/10; E = +-1/6 on W). There r_X = 9 for every context (E invertible on W) and the principal cosines are
1/3 (B,C) and 1/sqrt3 (A,B), (A,C): no cosine 1/2. Hence no such aggregated SDP certificate can bound r_X below 9
or force a single half-cosine. A bound on r_X must use the zero pattern (graph) of the events.
Plan: check all ingredients on the model (script pm_check.py), then work on degree one (idea 3).
- 12:16 pm_check.py / pm_check.log: projection model verified: r_X = 9 (all three contexts), cosines 1/3 (BC),
  1/sqrt3 (AB, AC), sigma = 0, 0.196, 0.196; Lemma 1.1, Lemma 3.73(d), KF19 identity and inequality for all |T| <= 2,
  Prop 3.100(d), tr(A'B'C') = -1, moment identity: all hold (errors <= 1.3e-15). Entry 1 is a valid DEAD END.

## entry 2 (12:25): uncovered pairs of near-rigid events (new local SDP), degree-one corollary
* Exact identity (any realization): for x != x' in X, w = w_x, h = E g_x, D = Pi_Y - Pi_Z,
  <g_x|Pi_Y|g_x'> = (3/4)s s' + (1/2)<w|E|w'> + (1/2)(<h|D w'> + <D w|h'>)   [Pi_Y = (1 + S + D)/2, Sw = Ew - w/2,
  SD + DS = 0]. A Y-uncovered pair (no common Y-neighbour) therefore needs E-mass on x, x'.
* sdp_unc.py: local Gram SDP of round6/d19/cert_path.py (psi, x^, x'^, Pi_Y x^, Pi_Z x^, Pi_Y x'^, Pi_Z x'^) with the
  hypothesis <Pi_Y x^|Pi_Y x'^> = 0: max c + c' = 0.216000 (= 27/125), attained at c = c' = 0.108, i.e. u + u' >= 0.056.
  Sanity: no hypothesis 2/9; G36 = 0 gives 0.177661 (R6-ORD); doubly uncovered gives 1/5 ((U1)).
* Consequence (degree one, d = 19): sum_{A-a} u = 9 c_a; if 9 c_a < 0.056 every pair of A - a has a common neighbour
  in B and in C. Covers the regime rho <= 0.045 (there c_a <= 0.045/9 = 0.005). Next: exact rational certificate.

## entry 3 (12:28): UNC-PAIR certified; checks; degree-one corollary DEG1-COVER
* cert_unc.py / cert_unc.json / cert_unc.log: exact rational certificate (17 relations of the local model + the
  hypothesis G35 = 0, multiplier -12967/10000), S = MU E00 - E11 - E22 - sum lam_k A_k positive definite by exact LDL^T
  (7 positive pivots, smallest 3.1e-4) for MU = 2163/10000. Hence (any realization, any dimension, any context sizes):
     c_x + c_x' < 2163/10000 + (12967/10000) s_x s_x' Re<g_x|Pi_Y|g_x'>       (UNC-LIN)
  and if x, x' have no common Y-neighbour (or just Re<g_x|Pi_Y|g_x'> <= 0): u_x + u_x' > 533/10000 = 0.0533.
* check_unc.py / check_unc.log: 21 rlz.py realizations, 10296 (pair, Y) cases: the identity for <g_x|Pi_Y|g_x'> to
  1.3e-15; the 17 local relations on the actual Gram matrices to 7e-16; (UNC-LIN) max of LHS - RHS = -6.1e-3 (H33-type
  rigid pairs are the tightest: 2/9 - 0.2163 - 1.2967/108 = -0.0061); 3165 Y-uncovered pairs, min u + u' = 0.123.
* DEG1-COVER (d = 19, N_B(a) = {b}, 9 c_a < 0.0533, in particular c_a <= 0.045 c_b): every pair of A - a has a common
  B-neighbour and a common C-neighbour [sum_{A-a} u = 9 c_a]. With DEG1-NB (n = |N_A(b)| = 4 when rho <= 0.045): the
  9 events of B - b cover >= 33 pairs of A - a, so some y != b has |N_A(y)| >= 4 (sum_{B-b} [C(n_y,2) - 3] >= 6);
  some z in C has |N_{A-a}(z)| >= 4. Locally such events are NOT excluded (column identity allows c_y up to 1/9 when
  U_y ~ 9 c_a); closing needs the two-sided pair masses (rigid value 1/12 per pair), i.e. an R6-MIN-type count.

## entry 4 (12:32): analytic (hand) version of UNC-PAIR and the general near-rigid covering corollary
* UNC-PAIR(a) [PROVED, hand proof; constants certified by interval arithmetic in unc_hand.py / unc_hand.log]:
  any realization, x != x' in a context X, Y another context: if u_x + u_x' <= T = 9/200 then Re<g_x|Pi_Y|g_x'> > 0,
  so x, x' have a common neighbour in Y (and in Z). Proof: from the identity
  2<g_x|Pi_Y|g_x'> - (3/2)s s' = <h|(1/2 + D)w'> + <(1/2 + D)w|h'>, Re<..> <= 0 gives
  (3/2) s s' <= eta A(u') + eta' A(u), eta = sqrt(u)/2 = |h|, A(u) >= |(1/2 + D)w| with
  A(u)^2 = om^2 + om eta - eta^2 + 2 eta sqrt((3/4)om^2 + om eta - eta^2), om^2 = |w|^2 = (8 + u)/9;
  A increasing on [0, T]; (sqrt u + sqrt u')/2 <= sqrt(2T)/2; (1-u)(1-u') >= 1 - T; and
  sqrt(2T)/2 A(T) = 0.1620961 < 0.1628735 = sqrt(1 - T)/6.  (Exact threshold of this analytic form: 0.04842,
  unc_analytic.py; the SDP threshold is 0.056, certified 0.0533 in cert_unc.py.)
* NR-COVER [PROVED]: any realization, A a 10-event context, a in A with c_a <= 1/200 (u-mass of A - a is 9 c_a <= T):
  every pair of A - a has a common neighbour in each other context Y; hence sum_{y in Y} C(|N_{A-a}(y)|, 2) >= 36,
  and if every y has |N_{A-a}(y)| <= 3 then |Y| >= 12 (robust form of the counting of Theorem 1.2).
  Computer-assisted extension: c_a < 533/90000 = 0.005922.
* In d = 19 (|Y| = 10, Theorem 3.94: c > 1/326): an event of probability <= 1/200 (resp. < 0.00592) forces, in each
  other context, an event with >= 4 neighbours among the other nine events of its context.
  Degree one with rho <= 0.045 (c_a <= 0.005, n = |N_A(b)| = 4): sum_{y in B - b} C(n_y, 2) >= 33.

## entry 5 (12:41): pair-overlap inequality checked; first-order count is balanced (why DEG1-COVER does not close)
* check_overlap.py / check_overlap.log: on the 21 test realizations (20592 ordered (pair, Y) cases)
  |(1/2 + D)w| <= A(u) (max excess 2.2e-16, equality at rigid events), <w|D|w> = 2 Re<h|Dw> and
  |Dw|^2 = (3/4)om^2 - eta^2 + e to 3.9e-15, and the pair-overlap inequality
  Re<g_x|Pi_Y|g_x'> >= (3/4)s s' - (1/4)(sqrt(u) A(u') + sqrt(u') A(u)) (max violation 5e-16; equality at rigid pairs).
* Tried: turn covering into a contradiction for c_a <= 1/200 via masses. Edge formula <g_x|g_y> = 3 s_x s_y +
  2<Eg_x|g_y> gives Re<g_x|Pi_Y|g_x'> = 9 s s' m(K) + O(sqrt(m(K))(sqrt u + sqrt u')) (K = common Y-neighbours), so
  each pair of A - a needs m(K) >= 1/12 - O(sqrt(u + u')), i.e. sum_y c_y C(n_y, 2) >= 3 - O(sqrt c_a). But the events
  with n_y = 3 contribute exactly 3 c_y and those with n_y != 3 are light (column identity
  c_y (3 f_y - 1)^2 <= f_y U_y), so the first-order count balances (as in the rigid case, where every pair has mass
  exactly 1/12): the contradiction can only come from second-order terms (Theorem 1.2 / 3.94 type). DEAD END for a
  first-order argument.
* Tried: the exact identity t = tr(P_9 E) = |A'B'|_F^2 + |A'C'|_F^2 - 9/2 - e_a (any 10-event context, from
  E = A' + B' + C' - (3/2)(1 - P)) to sharpen the dominant t-term of Theorem 3.94; it trades t for e_a (|e_a| <= 1/2),
  no gain without control of the cosine spectra. Not pursued further.

## entry 6 (12:47): UNC-COUNT - many uncovered pairs cost more u-mass (hand proof, interval-certified constants)
* D19C-UNC-COUNT [PROVED]. A 10-event context, a ∈ A, U = 9c_a = Σ_{A-a} u, Y another context, e = number of pairs of
  A - a with no common Y-neighbour. If e >= 1 then U >= (e/(e+1)) (1 - U)/(9 A(U)^2) =: R_e(U).
  Proof. For an uncovered pair, D19C-ID gives (1/6)√((1-u)(1-u')) = (3/2)s s' <= (√u A(u') + √u' A(u))/2; A is
  increasing on [0, 1) (η < ω/2 there) and u, u' <= u + u' <= U, so √u + √u' >= κ := √(1-U)/(3A(U)). Summing over the
  e uncovered pairs, Σ_x d_x √u_x >= eκ (d_x = number of uncovered pairs at x), and by Cauchy-Schwarz
  Σ_x d_x √u_x <= √(Σ_x d_x^2) √U with Σ_x d_x^2 = Σ_{uncovered xy}(d_x + d_y) <= e(e + 1) (d_x + d_y - 1 <= e).
  Hence e^2 κ^2 <= e(e+1)U.  R_e is decreasing in U and increasing in e, so U0 < R_e(U0) excludes e' >= e for all
  U <= U0. Interval arithmetic (unc_count.py / unc_count.log): e >= 1 impossible for U <= 0.045, e >= 2 for
  U <= 0.057, e >= 3 for U <= 0.063, e >= 4 for U <= 0.067, e >= 5 for U <= 0.069, e >= 6 for U <= 0.070
  (exact thresholds U*_e = 0.04537, 0.05787, 0.06384, 0.06733, 0.06963, 0.07126, ..., -> 0.08077).
* Corollaries. (i) c_a <= 7/900 (= 1/128.6) => in every other context Y at most 5 pairs of A - a are uncovered, so
  Σ_y C(n_y, 2) >= 31 and, if |Y| <= 10, some y has >= 4 neighbours in A - a (improves 1/200 of D19C-NRCOVER for
  this conclusion). (ii) Degree one in d = 19 (N_B(a) = {b}, n_b = |N_A(b)|) with c_a <= 7/900 and n_b <= 4: the nine
  events of B - b cover >= 31 - C(n_b - 1, 2) >= 28 > 27 pairs, so some y ∈ B - b has >= 4 neighbours in A - a.

## entry 7 (12:50): richer local models do not move the uncovered-pair optimum (guidance)
* sdp_unc2.py / sdp_unc2.log: adding Pi_Z Pi_Y x^, Pi_Y Pi_Z x^, Pi_Z Pi_Y x'^, Pi_Y Pi_Z x'^ (11 vectors, all
  idempotence/Hermiticity/psi-invariance/triangle-free relations): max c + c' under G35 = 0 stays 0.216000.
* sdp_unc3.py / sdp_unc3.log: adding the neighbourhood vectors p = P_{N_Y(x)} psi, p' = P_{N_Y(x')} psi (disjoint
  neighbourhoods; <p|p'> = 0, <p|Pi_Y x'^> = 0, <p|Pi_Z x^> = 0, ...): again 0.216000 (optimum c = c' = 0.108,
  f_Y(x) = f_Y(x') = 0.3). The local pair model is saturated at 27/125 (numerically); next idea 3 needs non-local input.

# FINAL REPORT (d19c, written 12:40-12:45 UTC, revised before the deadline)

Setting: GHZ realization, ψ, events g_x with s_x = <ψ|g_x> > 0, c_x = s_x^2, u_x = 1 - 9c_x = 4|Eg_x|^2 (Lemma 1.1),
E = F - 3/2 - (3/2)P, w_x = g_x - s_xψ, h_x = Eg_x = Ew_x (Eψ = 0), S = Π_Y + Π_Z - 1, D = Π_Y - Π_Z for a fixed
ordering (X, Y, Z) of the contexts. Facts used: S^2 + D^2 = 1, SD + DS = 0 (Π_Y, Π_Z projections); for w ∈ S_X ⊥ ψ,
Ew = Sw + w/2 (since Fw = w + (Π_Y + Π_Z)w, Pw = 0); Sψ = ψ, Dψ = 0 (ψ ∈ S_Y ∩ S_Z as Σ_Y c = Σ_Z c = 1).

## What is proved
1. D19C-PM (DEAD END, proved): idea (1) of the task (aggregated SDP from KF19 |T| <= 2, Lemma 3.73(d),
   Proposition 3.100(d), σ >= 0) cannot bound r_X or force cosines 1/2: the projection model satisfies all these
   ingredients with r_X = 9 and principal cosines 1/3, 1/√3 only.
2. D19C-ID (proved): exact identity 2<g_x|Π_Y|g_x'> - (3/2)s s' = <h|(1/2 + D)w'> + <(1/2 + D)w|h'> for x != x' in X,
   the bound |(1/2 + D)w| <= A(u), and the pair-overlap inequality
   Re<g_x|Π_Y|g_x'> >= (3/4)s s' - (1/4)(√u A(u') + √u' A(u)) (equality for rigid pairs).
3. D19C-UNC-A (proved, constants by interval arithmetic): u_x + u_x' <= 9/200 => x, x' have a common neighbour in
   each other context.
4. D19C-UNC-B (computer-assisted, exact rational certificate): c_x + c_x' < 2163/10000 + (12967/10000) s s'
   Re<g_x|Π_Y|g_x'>; hence a Y-uncovered pair has u_x + u_x' > 533/10000 (SDP optimum 0.056, numerical).
5. D19C-NRCOVER (proved): 10-event context A, a ∈ A with c_a <= 1/200 => every pair of A - a has a common neighbour in
   each other context Y; Σ_Y C(|N_{A-a}(y)|, 2) >= 36; if |Y| <= 11 some y has >= 4 neighbours in A - a
   (computer-assisted: c_a < 533/90000 suffices).
6. D19C-DEG1COVER (proved): d = 19, N_B(a) = {b}, c_a <= 1/200 (this contains the whole regime c_a <= 0.045 c_b,
   where moreover c_a ∈ (1/326, 1/200], c_b > 0.068 and |N_A(b)| = 4 by DEG1-NB): all 36 pairs of A - a are covered in B
   and in C, Σ_{y∈B-b} C(|N_A(y)|, 2) >= 36 - C(|N_A(b)| - 1, 2) (= 33 if |N_A(b)| = 4, forcing y != b with
   |N_A(y)| >= 4), and some z ∈ C has >= 4 neighbours in A - a.
7. D19C-UNC-COUNT (proved, constants by interval arithmetic): with U = 9c_a and e the number of Y-uncovered pairs of
   A - a, e >= 1 forces U >= (e/(e+1))(1 - U)/(9A(U)^2); e.g. c_a <= 7/900 (1/128.6) leaves at most 5 uncovered pairs,
   so in d = 19 some y in each other context has >= 4 neighbours in A - a, and in degree one with n_b <= 4 some
   y ∈ B - b does.

## Table of remaining sub-cases (d = 19 is NOT excluded)
| sub-case | status after d19c |
|---|---|
| degree one, ρ = c_a/c_b <= 0.045 (n = 4; c_a ∈ (1/326, 1/200]) | open; all pairs of A - a covered in B and C, heavy-degree events forced in B - b and C; first-order mass count balanced, needs a second-order (Thm 3.94-type) count |
| degree one, c_a ∈ (1/200, 1/25] (automatically ρ > 0.045) | open; for c_a <= 7/900 at most 5 uncovered pairs per context and (n_b <= 4) a y ∈ B - b with >= 4 neighbours in A - a (D19C-UNC-COUNT); nothing for c_a > 0.009 |
| degree one, ρ > 0.045 and c_a <= 1/200 | covering as in 6 (only 36 - C(n_b - 1, 2) pairs forced on B - b); open |
| r_X >= 3 / number of cosines 1/2 | open; provably needs the zero pattern (D19C-PM) |
| exclusion of d = 19 | open |

## Claims with proofs

### D19C-PM [DEAD END; the model facts are PROVED, checked numerically]
Statement. Let W = ⊕_{j=1}^9 R^2 (dim 18) and in each plane take the unit vectors β = (1, 0), γ with <β|γ> = 1/3 and
α ∥ β - γ; A' = span of the nine α's, B' = nine β's, C' = nine γ's; C^19 = Cψ ⊕ W, S_X = Cψ ⊕ X', and in each S_X an
orthonormal "flat" basis with |<ψ|g_x>|^2 = 1/10 (generic, as in pm_check.py). Then E = A' + B' + C' - (3/2)(1 - P) has E^2 = (1 - P)/36,
tr E = 0, (3/2)tr E^2 + tr E^3 = 3/4, tr(A'B'C') = -1, u_x = 1/10 = 4|Eg_x|^2 (Lemma 1.1), Σ_X u = 1, KF19 for all
T with |T| <= 2 (with equality), Lemma 3.73(d), Proposition 3.100(d) and σ >= 0 all hold, while E|X' is injective
(r_X = 9 for all three contexts) and the cosines are 1/3 (B'C') and 1/√3 (A'B', A'C'), never 1/2.
Proof. In one plane the three projections p_α + p_β + p_γ have trace 3 and, for three lines at angles with
cos^2 = 1/9, 1/3, 1/3, the 2x2 matrix p_α + p_β + p_γ - 3/2 is traceless with determinant -1/36 (direct computation;
cos(β, β - γ) = (2/3)/√(4/3) = 1/√3), so its eigenvalues are ±1/6; summing over the nine planes gives E^2 = W/36,
tr E = 0, tr E^3 = 0, tr E^2 = 1/2, so (3/2)(1/2) + 0 = 3/4. tr(A'B'C') = 9 <α|β><β|γ><γ|α> = 9(1/√3)(1/3)(-1/√3)
= -1 for the sign α ∝ β - γ. |Eg_x|^2 = |w_x|^2/36 = (9/10)/36 = 1/40. Injectivity: E is invertible on W.
The remaining identities/inequalities were evaluated numerically (pm_check.py): Lemma 1.1 1.2e-16, Lemma 3.73(d)
5.0e-16, KF19 identity 8.0e-16 with slack min 3.9e-16 >= 0, Proposition 3.100(d) 1.3e-15, σ >= 0 for all pairs.
Consequence: no inequality that is a consequence of these ingredients alone implies r_X <= 8 or a cosine 1/2; any
such bound must use the zero pattern (triangle-freeness, neighbourhoods), which flat bases violate (all overlaps
nonzero). Files: pm_check.py, pm_check.log.

### D19C-ID [PROVED; checked on the test realizations]
Statement. Any realization, any dimension, x != x' in a context X, Y another context, η = |h| = √u/2,
ω^2 = |w|^2 = 1 - c = (8 + u)/9, e = <w|E|w> (real). Then
 (i) <g_x|Π_Y|g_x'> = (3/4)s s' + (1/2)<w|E|w'> + (1/2)(<h|Dw'> + <Dw|h'>), equivalently
     2<g_x|Π_Y|g_x'> - (3/2)s s' = <h|(1/2 + D)w'> + <(1/2 + D)w|h'>;
 (ii) |Dw|^2 = (3/4)ω^2 - η^2 + e, <w|D|w> = 2 Re<h|Dw>, and |(1/2 + D)w| <= A(u) where
     A(u)^2 = ω^2 + ωη - η^2 + 2η √((3/4)ω^2 + ωη - η^2);
 (iii) Re<g_x|Π_Y|g_x'> >= (3/4)s s' - (1/4)(√u A(u') + √u' A(u)).
Proof. (i) Π_Y = (1 + S + D)/2 and <g_x|g_x'> = 0. With g = w + sψ, Sψ = ψ, Dψ = 0, w ⊥ ψ:
<g|S|g'> = <w|S|w'> + s s', and Sw' = h' - w'/2, <w|w'> = -s s', so <g|S|g'> = <w|E|w'> + (3/2)s s'. Further
<h|Dw'> + <Dw|h'> = <Sw + w/2|Dw'> + <Dw|Sw' + w'/2> = <w|(SD + DS)|w'> + <w|D|w'> = <w|D|w'> = <g|D|g'>. Adding,
<g|Π_Y|g'> = (1/2)(<w|E|w'> + (3/2)s s' + <w|D|w'>). The second form follows from <w|E|w'> = <w|h'> = <h|w'>.
(ii) |Dw|^2 = <w|(1 - S^2)|w> = ω^2 - |h - w/2|^2 = (3/4)ω^2 - η^2 + Re<h|w>, and Re<h|w> = <w|E|w> = e.
w = 2h - 2Sw gives <w|D|w> = 2<h|Dw> - 2<w|SD|w>; SD is anti-Hermitian (SD = -DS = -(SD)^†), so <w|SD|w> is imaginary
while <w|D|w> is real: <w|D|w> = 2 Re<h|Dw>, |<w|D|w>| <= 2η|Dw|. Hence |(1/2 + D)w|^2 = ω^2/4 + <w|D|w> + |Dw|^2
<= ω^2/4 + 2η|Dw| + |Dw|^2 with |Dw|^2 <= (3/4)ω^2 + ωη - η^2 (|e| <= ωη), which is A(u)^2.
(iii) Real part of the second form of (i) and Cauchy-Schwarz: |<h|(1/2 + D)w'>| <= η A(u'), and symmetrically.
Checks: check_unc.py (identity (i) on 10296 (pair, Y) cases of the 21 rlz.py realizations, max error 1.3e-15) and
check_overlap.py ((ii) identities 3.9e-15, |(1/2 + D)w| - A(u) <= 2.2e-16, (iii) violation <= 5.1e-16 over 20592
ordered cases; equality at rigid events/pairs).

### D19C-UNC-A [PROVED; the numerical constant certified by interval arithmetic]
Statement. Any realization, x != x' in a context X, Y another context. If u_x + u_x' <= T = 9/200 then
Re<g_x|Π_Y|g_x'> > 0; in particular x and x' have a common neighbour in Y (and, exchanging Y and Z, in Z).
Proof. Suppose Re<g_x|Π_Y|g_x'> <= 0. By D19C-ID(i),(ii): (3/2)s s' <= η A(u') + η' A(u). A is increasing on [0, T]:
η <= √T/2 < 0.11 < ω/2 (ω >= √(8/9)), so ω^2 + ωη - η^2 and (3/4)ω^2 + ωη - η^2 increase in η and in ω, both of which
increase with u. Hence η A(u') + η' A(u) <= ((√u + √u')/2) A(T) <= (√(2T)/2) A(T). On the other side
(3/2)s s' = (1/6)√((1 - u)(1 - u')) >= (1/6)√(1 - T). But √(2T)/2 · A(T) = 0.1620961... < 0.1628735... = √(1 - T)/6
(mpmath interval arithmetic, 40 digits: unc_hand.py). Contradiction. If x, x' have no common Y-neighbour then
<g_x|Π_Y|g_x'> = Σ_y <g_x|g_y><g_y|g_x'> = 0.
Remark: the exact threshold of this Cauchy-Schwarz argument is u + u' = 0.04842 (unc_analytic.py, numerical).
Files: unc_hand.py/.log, unc_analytic.py/.log.

### D19C-UNC-B [COMPUTER-ASSISTED; exact rational certificate]
Statement. Any realization, any dimension, x != x' in X, Y another context:
  c_x + c_x' < 2163/10000 + (12967/10000) s_x s_x' Re<g_x|Π_Y|g_x'>.
In particular, if x, x' have no common neighbour in Y (or just Re<g_x|Π_Y|g_x'> <= 0), then c_x + c_x' < 0.2163,
i.e. u_x + u_x' > 533/10000 = 0.0533. (Numerically the optimum of the local SDP is c = c' = 0.108, u + u' >= 0.056.)
Proof. Real Gram matrix G (PSD, also for complex realizations: Re of a PSD Hermitian matrix is PSD) of the seven vectors
ψ, x^ = s g_x, x'^ = s' g_x', Π_Y x^, Π_Z x^, Π_Y x'^, Π_Z x'^. It satisfies the 17 linear relations of
round6/d19/cert_path.py (listed in cert_unc.py with their meaning: <ψ|x^> = |x^|^2 = c, <x^|x'^> = 0, <ψ|Π_V x^> = c
since ψ ∈ S_V, idempotence/Hermiticity of Π_V, and <Π_Y x^|Π_Z x^> = 0 by triangle-freeness). With the rational
multipliers λ_k of cert_unc.json, S = MU E00 - E11 - E22 - Σ_k λ_k A_k (MU = 2163/10000, the multiplier of the
term G35 = <Π_Y x^|Π_Y x'^> = s s' Re<g_x|Π_Y|g_x'> being -12967/10000) is positive definite by exact LDL^T over Q
(7 positive pivots, smallest 3.1e-4). Then 0 < <S, G> = MU - c - c' + (12967/10000) G35.
Checks: cert_unc.py (exact verification), check_unc.py: the 17 relations vanish on the actual Gram matrices to 7e-16;
the inequality holds on all 10296 cases (max LHS - RHS = -6.1e-3, rigid pairs tightest); 3165 Y-uncovered pairs in the
test realizations, min u + u' = 0.123. Files: cert_unc.py, cert_unc.json, cert_unc.log, sdp_unc.py/.log,
check_unc.py/.log.

### D19C-NRCOVER [PROVED; computer-assisted extension]
Statement. Any realization, A a context with 10 events, a ∈ A with c_a <= 1/200. Then every pair of A - a has a common
neighbour in each other context Y, Σ_{y∈Y} C(n_y, 2) >= 36 with n_y = |N_A(y) - {a}|, and if all n_y <= 3 then
|Y| >= 12. In particular in (10,10,10), (10,10,11), (10,11,11) some y ∈ Y has n_y >= 4. With D19C-UNC-B the same holds
for c_a < 533/90000 = 0.00592.
Proof. Σ_{x∈A} u_x = 10 - 9 = 1, so Σ_{x∈A-a} u_x = 1 - u_a = 9c_a <= 9/200, and u >= 0 gives u_x + u_x' <= 9/200 for
every pair of A - a; apply D19C-UNC-A. Each of the 36 pairs is contained in N_A(y) - {a} for some y; count.

### D19C-DEG1COVER [PROVED]
Statement. d = 19, N_B(a) = {b} (cross-degree one) and c_a <= 1/200 - in particular whenever ρ = c_a/c_b <= 0.045.
Then all 36 pairs of A - a have a common neighbour in B and in C; Σ_{y∈B-b} C(|N_A(y)|, 2) >= 36 - C(n_b - 1, 2)
(n_b = |N_A(b)|); in the regime ρ <= 0.045 (where n_b = 4 by DEG1-NB, c_a ∈ (1/326, 1/200] and c_b > 0.068) this is
>= 33, so some y ∈ B - b has |N_A(y)| >= 4; and some z ∈ C has >= 4 neighbours in A - a.
Proof. ρ <= 0.045 and c_b <= 1/9 give c_a <= 1/200; c_a > 1/326 (Theorem 3.94) gives c_b > 1/(326 · 0.045) > 0.068.
Apply D19C-NRCOVER. For y ∈ B - b, a is not adjacent to y, so N_A(y) - {a} = N_A(y); b covers exactly the
C(n_b - 1, 2) pairs inside N_A(b) - {a}; nine terms C(n, 2) <= 3 sum to at most 27 < 33; ten C-terms <= 3 sum to
30 < 36. Remark: locally such events are allowed (PRIOR-COLID gives only c_y (3f_y - 1)^2 <= f_y U_y with
U_y = Σ_{N_A(y)} u <= 9c_a, i.e. c_y <= 0.195 for |N_A(y)| = 4).

### D19C-UNC-COUNT [PROVED; constants certified by interval arithmetic]
Statement. Any realization, A a 10-event context, a ∈ A, U = 9c_a, Y another context, e = number of pairs of A - a
without common Y-neighbour. If e >= 1 then U >= R_e(U) := (e/(e+1))(1 - U)/(9A(U)^2). Certified consequences:
e = 0 if U <= 0.045; e <= 1 if U <= 0.057; e <= 2 if U <= 0.063; e <= 3 if U <= 0.067; e <= 4 if U <= 0.069;
e <= 5 if U <= 0.070 (c_a <= 7/900). Hence for c_a <= 7/900: Σ_y C(|N_A(y) - {a}|, 2) >= 31 in every other context,
some y has >= 4 neighbours in A - a when |Y| <= 10, and in degree one (d = 19, N_B(a) = {b}, |N_A(b)| <= 4) some
y ∈ B - b has >= 4 neighbours in A - a.
Proof. Σ_{A-a} u = 1 - u_a = U, so u + u' <= U for every pair of A - a. For an uncovered pair <g_x|Π_Y|g_x'> = 0 and
D19C-ID(i),(ii) give (1/6)√((1-u)(1-u')) <= (√u A(u') + √u' A(u))/2 <= (A(U)/2)(√u + √u') (A is increasing on [0, 1):
η < ω/2 there); with (1-u)(1-u') >= 1 - U this is √u + √u' >= κ = √(1-U)/(3A(U)). Summing over the e uncovered pairs,
eκ <= Σ_x d_x √u_x <= √(Σ_x d_x^2) √U, and Σ_x d_x^2 = Σ_{uncovered xy}(d_x + d_y) <= e(e+1) because the uncovered pairs
meeting {x, y} number d_x + d_y - 1 <= e. So e κ^2 <= (e+1)U. R_e decreases in U and increases in e, so U0 < R_e(U0)
excludes e' >= e for all U <= U0; the six values U0 were checked with mpmath interval arithmetic (margins >= 4.0e-4).
Counting: |Y| <= 10 events with <= 3 neighbours each cover <= 30 < 31 pairs; for degree one, b covers
C(|N_A(b)| - 1, 2) <= 3 pairs and nine events with <= 3 neighbours cover <= 27 < 28.
Files: unc_count.py, unc_count.log.

## Dead ends
* Idea (1) (aggregated SDP from KF19 + 3.73(d) + 3.100(d) + σ >= 0): blocked by the projection model (D19C-PM).
* First-order mass counting for degree one with ρ <= 0.045: pair-overlap + edge formula give each pair of A - a a
  common-neighbour mass 1/12 - O(√(u + u')), so Σ_y c_y C(n_y, 2) >= 3 - O(√c_a); this is balanced by the events with
  n_y = 3 (each contributing exactly 3c_y) - exactly as in the rigid case - and the column identity does not make the
  events with n_y >= 4 light enough (c_y <= f_y U_y/(3f_y - 1)^2 allows c_y up to 0.195); no contradiction at first
  order. Heavy/light refinements lose a factor |Y| on Σ_y U_y.
* Refining the final inequality of Theorem 3.94 at c = 1/200: RHS ≈ 0.281 > 1/5; the term t/2 + kΓ ≈ 0.177
  dominates; degree one improves only the √c term (≈ 0.01); the identity t = |A'B'|_F^2 + |A'C'|_F^2 - 9/2 - e_a
  only trades t for e_a.
* Column identity alone cannot bound degree >= 4 B-events in the near-rigid regime (see remark in D19C-DEG1COVER).
* Richer local pair models (11 vectors with Pi_Z Pi_Y x^ etc.; or the neighbourhood vectors P_{N_Y(x)} psi,
  P_{N_Y(x')} psi): the Y-uncovered optimum stays c + c' = 0.216 (sdp_unc2.py, sdp_unc3.py; numerical).
* Integrality over pairs of A - a (dual of step 1 of Theorem 3.94): for every real λ,
  Σ_{x≠x'} |η_xx'|^2 >= 2λ Σ_{x≠x'} s s' Re η_xx' - λ^2 Σ_{x≠x'} m_xx' c c' (η_xx' = <g_x|Π_V|g_x'>, m_xx' = number of
  common V-neighbours; pairs with m = 0 contribute 0). For nine rigid events (p_V(x) = 1/3, F_v = 1/3, k_v = 3) it gives
  tr T_V^2 >= 1 + 6/|V| and with Σ_V tr T_V^2 = 3 again |V| >= 12 (a third proof of the count of Theorem 1.2). But it
  improves on the trivial Σ|η - λ s s'|^2 >= 0 only through uncovered pairs (Σ m c c' < Σ c c'), and D19C-NRCOVER says
  there are none when c_a <= 1/200: in the window the covering is done by light high-degree events, and a contradiction
  must use their masses (√u-order terms), not counts. (Heuristic analysis, not a claim.)

## Next ideas
1. Second-order count in the window c_a ∈ (1/326, 1/200]: redo Theorem 3.94 with the new inputs (all 36 pairs
   covered; the pair-overlap inequality D19C-ID(iii) for each pair; dual integrality over pairs of A - a:
   Σ_{x≠x'}(|η_xx' - (3/4)s s'|^2 + (m_xx' - 1)(9/16)c c') >= 0 with η_xx' = <g_x|Π_Y|g_x'>, m_xx' >= 1 now for all
   pairs). Success would close the whole degree-one regime ρ <= 0.045 (there c_a <= 1/200).
2. Three-event local SDP (ψ, x^, x'^, x''^ and their Π_Y, Π_Z images) with hypotheses on which pairs/triples share a
   Y-neighbour: quantitative obstructions to the covering designs forced by D19C-NRCOVER (36 pairs by 10 sets).
3. Improve D19C-UNC-B with NON-local input (the local pair model is saturated at 0.216, entry 7): e.g. a third
   event of X or the event a itself with its degree-one data (Π_B g_a = (s_a/s_b) g_b); a threshold u + u' > 0.1 would
   extend NR-COVER to c_a <= 0.011 and reach part of c_a ∈ (1/200, 1/25].
4. For r_X: use UNC-type local relations together with the rank formula r_A = 9 - dim(A' ∩ span{m_j : k_j(BC) = 1/2});
   aggregated identities alone are insufficient (D19C-PM).
