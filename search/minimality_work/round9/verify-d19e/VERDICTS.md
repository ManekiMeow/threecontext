# Referee verdicts for direction d19e (round 9)

Start: Sat Dec 26 07:25:45 UTC 2026. Deadline: 08:25:45 UTC 2026-12-26 (60 minutes of working time).

Verdicts are appended as soon as they are reached.

## Setup (07:33 UTC)
Read CONTEXT2-9, the d19e NOTES.md (with its final report), and in exclusions/13: 3.83, 3.94, 3.100, 3.114, 3.115,
3.116. Claims to referee (status proved): D19E-MRANGE, D19E-B2, D19E-NB7, D19E-NBTHR, D19E-HSID, D19E-HSB, D19E-C0,
D19E-XB. Numerical claim D19E-SCAN: reproducibility only. D19E-N4-FIRSTORDER is a dead end (comment only).
No PRIOR- claims in the attack result.
Plan: re-derive every step by hand; my own independent checker (ref_checks.py: U' built as span{g_x : x != a}
minus the line psi - s_a g_a, i.e. not the attack's construction) on all 21 realizations of rlz.py; exact
(sympy / Fraction) checks of every elementary inequality and constant; my own scan of the scalar constraint system
behind NB7/NBTHR, to hunt for feasible points below the claimed thresholds; rerun the attack's scripts.

## Numerical check of the general identities (07:38 UTC)
ref_checks.py (log ref_checks.log), my own code, U' built by QR as span{g_x : x != a} minus the line psi - s_a g_a.
21 realizations, 1592 (X, a, Y) cases, 19850 y-instances (zero-probability y included), 5560 edges a ~ b with c_b > 0:
HSID err 1.6e-15, norm formula 9e-16, tau formula 8.9e-15 (2c_a/(1-c_a) for the 90 events of 10-contexts: 2.7e-15),
XB identity 2.1e-15, B2 formula 3e-16, general column identity 3.0e-15, C0 general form (beta = 0 and exact numerator,
57 instances incl. zero-probability z) 5.8e-16; all inequalities hold (min slacks between -2.8e-15 and -1e-16, rounding);
MRANGE on all 46080 subsets M of X - a for the 90 events of 10-contexts (min slack -2.8e-15).
Reproducibility remark: the attack's "at most 0.60 of the budget is used" holds only when zero-probability y are skipped
(0.6007, reproduced). Including them, the degenerate realizations (zero-probability event e in Y) use the budget
fully (ratio 1.0000, slack -2.5e-16): HSB is sharp, which is consistent (not a counterexample).
The attack's own scripts check_nb/check_hs/check_c0/check_c0g/check_xb were rerun: see below.

