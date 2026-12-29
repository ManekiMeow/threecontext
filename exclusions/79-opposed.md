# Singletons cannot point in opposite directions

**Theorem 3.116w (integer certificates).** In a (10,10,10)
realization, if x in C sees just b in B, **every** event of B
has at least two actual neighbours in C. The same holds for
all choices of the two contexts, in all dimensions over ℝ or ℂ,
and in any triangle-free extension. No maximality assumption
is needed.

## 1. Both reverse degrees must be three

Suppose also that y in B sees just u in C. The two singletons
cannot be adjacent by Proposition 3.116a. By
[Theorem 3.93w](45-leaf-edge.md) every other event in each of
these contexts has at least three neighbours in the opposite
context. In particular b and u have reverse degrees at least
three. By [Theorem 3.116f](51-reverse-limit.md) these degrees
are at most four, and [Theorem 3.116u](77-four-unique.md)
rules out four in the presence of the other singleton.

Put S=N_C(b)∖{x}, R=C∖({x}∪S), D=B∖{b}, J=N_A(b), H=A∖J.
The pair S and the seven rows of R are now fixed. Each row of
R sees J. Otherwise it could be joined to b, making reverse
degree four while retaining the two singletons. Also

    3 ≤ |J| ≤ 5,     3 ≤ |N_A(u)| ≤ 5.

The lower bounds follow from [Theorem 3.116p](67-no-eight.md)
and the upper bounds from [Proposition 3.116c](36-leaf.md)
since both reverse degrees are three. Add all missing edges
from x to H, preserving triangle freedom and both singletons.
Write h=|H|, so h is five, six or seven.

## 2. Five tests with one or two groups in R

Apply the [reverse-degree model](51-reverse-limit.md) with
two rows of S. Use the general pair bounds as in
[Theorem 3.116q](69-four-rows.md), including the reflected
Bessel and difference-of-projections tests but no row bounds
specific to reverse degree four or five. Keep column C-degrees
at most seven. A column profile gives its counts in the row
groups, excluding x. Include x when calculating the full degree
of columns in H or the column b.

First use only S,R. Impose at least 28 edges from C to each
other context by [Theorem 3.93aj](72-disjoint-four.md).
Use the following violations, each expressed as a sum of
column counts at least one.

* For h=5 some column in D or J sees just one C-row.
* For h=6,7 some column in D sees just one C-row, in S.

These three tests give strict contradictions. In particular for
the remaining h the unique neighbour u of y lies in R.

For h=6,7 split off u as its own group between S and R∖{u},
with group sizes 2,1,6. Require the following.

* Exactly one column in D has profile (0,1,0), namely y. Every
  other column in D has degree at least three by Theorem 3.93w.
* The total count of contacts with u, read from the middle
  coordinate of the profiles, is three in D and between three
  and five in H and J together.
* Every B-column other than y has mass t at least 16/25, since
  t_y≤9/25 and any two masses sum to at least one.

Both tests give strict contradictions. This rules out the two
singletons in the actual support. A singleton in an extension is
also a singleton on the support by positivity, so the assertion
follows in every extension. ∎

## Verification

    python -S search/degree30/verify_opposed.py
    python -S search/degree30/audit_reverse_limit.py

The [checker](../search/degree30/verify_opposed.py) uses the
[five integer certificates](../search/degree30/opposed.json.gz)
and the error bounds of the reverse-degree model. The second
command independently checks the base equations and Gram blocks
on indefinite Hermitian examples, including the new group sizes.
