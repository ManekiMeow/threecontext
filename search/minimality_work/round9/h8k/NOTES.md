# round9 / h8k : finish eight common trine planes in (10,11,11)

START: Fri Dec 25 19:34:23 UTC 2026
DEADLINE: Fri Dec 25 21:14:23 UTC 2026 (100 minutes working time)

## Log

- 19:34 started; reading CONTEXT2..9, exclusions/13 Sections, round8 h8close.
- 19:42-19:52 reading done (CONTEXT2-9, exclusions/13 3.73-3.76, 3.86, 3.101-3.104, 3.117-3.119, 01 Thm 3.1, 03 Cor 3.2,
  round8 h8close NOTES + VERDICTS). Exploration (no claims yet):
  * theta_region.py: max over the allowed (nu_Y, nu_Z, chi_Y, chi_Z) (3.101(g), nu_Y + nu_Z <= 1) of
    min(theta_ex,Y, theta_ex,Z) is about 2.30 (at nu_Y = nu_Z = 0.345, chi^2 = 0.653); so "both theta large" is NOT
    excluded by the tail geometry: per-event column bounds (COLB/theta_ex) cannot close k = 2 alone.
  * S18-type deficiency vectors d_a = z - n_a (Bloch) for the H8 frame y_a in C^2: Sum_{a<b} d_a.d_b = 0 and for every
    x: P(N_A(x)) := Sum_{a<b in N_A(x)} d_a.d_b = 18|R_x|^2 - 2U_x(1 - U_x) = 2 delta_x^2/|f_x|^2 - 2U_x(1-U_x),
    delta_x = n_x - 3 - U_x (the last form uses COL-CS). In S18 (chi = 0) P = 0 on 3-sets; in H8 the n_x >= 4 events
    are needed for covering and the identity is only the pair count plus corrections: no contradiction (DEAD END for a
    direct S18 transfer; the identity itself is trivial given COL-CS).
  * Perturbative (nearly rigid) counting again needs u ~ 1e-3 (confirms round-8 dead end).
