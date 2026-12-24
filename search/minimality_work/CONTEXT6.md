# Round-6 briefing (read after CONTEXT2.md - CONTEXT5.md, which it extends)

In the repository now (exclusions/13-pair-reduction.md):
* Section 6, statements 3.63-3.72: splits and upward closure, exact pairs, blow-up reduction, Lemma 3.68 (one-line
  tail), dimension 20, 3-path coupling.
* Section 7 "Sub-cases of the nine-block regime", statements 3.73-3.83 (the round-4 verified results):
  - 3.73: sector lemma; block form of Lemma 1.1.
  - 3.74: common trine planes; the rank r of E on a 10-context gives 9 - 2r <= n_t <= 9 - r.
  - 3.75: rank-one calculus.
  - 3.76: no eight common trine planes in (10,10,x); in (10,11,11) the generic tail, and D_Y, D_Z disconnected.
  - 3.77: sector correlation.
  - 3.78: seven-plane normal form; splits.
  - 3.79-3.81: aligned pairs (calculus, positivity, near-isoclinic exclusion).
  - 3.82: connectivity and Hall conditions.
  - 3.83: cross-degree one.
* Section 9 has bullets for GLOBAL-ID, PARSEVAL, MERGEQ and NOGO.
* Cite all of these by number. Next free statement number: 3.84.

Round-5 proofs, claims and verdicts: round5/round5_results.json (keys "attack:<key>", "verify:<key>"), with running logs
in round5/<key>/NOTES.md and referee reports in round5/verify-<key>/VERDICTS.md. Everything below is verified but not
yet in exclusions/13.

## seven: one scope gap, now fixed
Setting: x in {10,11,12}. The referee found that NT and RK1-8 cover only x <= 12, so the scope is restricted to these x.
* SEV-BC1. In the seven-plane case of (10,10,x), the pair (B, C) satisfies (T2) of Lemma 3.68 with the line b':
  Pi_B Pi_C Pi_B = P + (Pi_B - P - b'b'^*)/4 + nu_BC b'b'^*. It has eight principal cosines 1/2 and a ninth,
  ||P_C' b'||.
* SEV-HALF8 (general). Suppose S_B cap S_C = C psi, |B|, |C| >= 10, and 1/2 is a principal cosine of multiplicity at
  least |B| - 2. Then (T2) holds with one line, D_C^B is disconnected, and some B-event or C-event has at least 4
  neighbours in the other context.
* SEV-BC3. D_C^B is disconnected, and D_B^C is too when |C| = 10. D_C^B lies inside the explicit union of complete
  bipartite graphs and cliques given by conj(r_b) r_b'' = -K, where r = <b'|g_b>/s_b and K = 3/(4 nu_BC - 1).
* SEV-DEG (conditional exclusion). The seven-plane case forces a B-C degree of at least 4.
* SEV-EDGE. The B-C edge formula.
* SEV-ROW. The (B,C) row term is an indefinite quadratic form, which is why the step f <= 1/3 of Lemma 3.68 fails.
* SEV-GD (general identity). Pi_X(Pi_Z E + E Pi_Z)Pi_X = Pi_X E^2 Pi_X + Pi_X Pi_Z Pi_X - Pi_X/4 - (3/4)P.
* SEV-R19. In d = 19 the seven-plane configuration is real.

## eightplanes: one fixable gap, now fixed
* EP-TAIL: explicit tail formulas, u_y = A_y^2 + B_y^2 + 4 sqrt(nu_Y) kappa A_y B_y.
* EP-YGRAM; EP-KER (the kernel of G_AY is spanned by conj(b)).
* EP-COLROW, as corrected:
  - (COL) c_y(n_y - 3 - U_y) + (1 - U_y)Phi_y^2 = kappa B_y Phi_y, and (ROW).
  - B_y Phi_y <= 0 implies n_y <= 3; n_y >= 4 implies kappa B_y Phi_y > 0.
  - sum_y B_y Phi_y = kappa > 0.
  - NOT decided: whether the column sign f_A(y) <= 1/3, i.e. Phi_y D_y >= 0 with D_y = (1 - U_y)Phi_y - kappa B_y,
    fails for some y.
* EP-PHASE (phases are rigid along graphs of disjoint neighbourhoods); EP-DEGPHI; EP-LOC.
* Reduction (referee): eight planes in (10,11,11) are excluded as soon as D_Y or D_Z is CONNECTED. Every proper
  component must be excluded; excluding isolated vertices is necessary but not sufficient.

## aligned2: all claims correct
* AL2-DICH: edge and non-edge relations in block coordinates. AL2-ZB: zero-block rank bounds. AL2-LOWRANK. AL2-DIMV.
* MIXED profile: every kappa_j is 1/3 or 2/3, with m blocks at 1/3.
  - c_a = 1/10 for all a.
  - Z-neighbourhoods have 3 or 4 A-events; size-4 Z-events are rigid.
  - Explicit Gram matrices; Z-uncovered pairs are characterised (AL2-MIX, -MIX-Z10, -MIX-Y, -MIX-F4, -MASS-F4,
    -1111-CLASS).
* Computer-assisted exclusions: (12,10) for every m; (11,11) for m = 1, 2, 7, 8; (10,12) for m = 7, 8.
* Open: (11,11) for m = 3..6; (10,12) for m = 1..6; the non-mixed aligned case outside the AL-NI boxes.

## Open after round 5
* Rank one with seven planes. In (10,10,x) it is excluded under the degree condition of SEV-DEG; otherwise open. Its
  smallest instance is d = 19 (10,10,10).
* Eight planes in (10,11,11): need D_Y or D_Z connected.
* The aligned case: as listed above.
* The general nine-block regime (rank r >= 2), d = 19, and Conjecture 3.58.

## Caching and time rules (as before, with round6)
* Working folder: /home/user/threecontext/search/minimality_work/round6/<your-key>/. Never run git; a background job
  commits it every 10 minutes, small *.log files included.
* Running log: NOTES.md (VERDICTS.md for referees). Append after every significant step, at least every 15-20 minutes.
  If it already exists when you start, read it and continue from it.
* Small scripts only, with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; foreground commands under 2 minutes.
* Your deadline is counted from when you start. Run `date -u` first and write the start time and deadline at the top
  of your log. At the deadline, stop, write the final report into the log, and return it.
* Sessions can be paused externally (usage limits). If you notice a long gap, count only working time.
