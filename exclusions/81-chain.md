# A singleton cannot be followed by another singleton

**Theorem 3.116y (integer certificates).** Suppose x in C sees
only b in B in a (10,10,10) realization. Then **every event in A
has at least two actual neighbours in C**. Together with
[Theorem 3.116w](79-opposed.md) this gives at least two actual
C-neighbours for every event outside C. The result holds in
all dimensions over ℝ or ℂ and in every triangle-free extension.

Equivalently, draw an arrow between contexts if some event in
the first sees a singleton in the second. The arrow into C
and the arrow out of C could involve different events of C.
Even this is impossible.

## 1. Completing the contacts in the right order

Suppose also y in A sees only u in C. Work on the actual
support, since both singletons persist there. Necessarily u≠x
by [Theorem 3.116p](67-no-eight.md), which gives u at least
three B-neighbours. Write J=N_A(b), H=A∖J, D=B∖{b}.

First, if b misses u, join b to y. This is safe because y sees
only u in C. If b sees u, it necessarily misses y. Use the
resulting J,H and join b to every row of C missing J.
Both singleton arrows are still present. By Theorems
[3.116f](51-reverse-limit.md) and [3.116u](77-four-unique.md)
the reverse degrees at b and u are each two or three. Their
total degrees are at most eight by Proposition 3.116c.
In particular with k=|N_C(b)| and h=|H|,

    k+2 ≤ h ≤ 7,     2 ≤ |N_A(u)| ≤ 3,    3 ≤ |N_B(u)| ≤ 6.

Put S=N_C(b)∖{x}, R=C∖({x}∪S). Every row of R meets J.
Now join x to all of H. This does not change any of these
counts. There are two possibilities.

* If u belongs to R, then y belongs to J and still sees only u in C.
* If u belongs to S, then y belongs to H. It now sees x and u in C,
  but **the projection of f_x onto y is zero**, since xy is an
  added edge. Its mass is still at most 9/25.

In both cases all other A-columns have C-degree at least three
by [Theorem 3.93w](45-leaf-edge.md) on the original support.

## 2. Fourteen tests

Apply the same [reverse-degree test](79-opposed.md) with
k−1 rows of S and 10−k of R, splitting u off at the start of
its group. Omit empty groups. For each of the seven pairs h,k
test u in S and u in R. Use the side bound seven and require
at least 28 edges from C to each of A,B. Every column in D has
C-degree at least two by Theorem 3.116w.

Require exactly one exceptional A-column with the indicated
contacts. Its profile completely specifies its C-neighbours.
In the S case set its x-projection energy to zero. Impose
the mass bound 9/25 on y and the consequent lower bound
16/25 on the other A-columns. Count contacts at u from the
column tables and impose both displayed side bounds and
the total bound eight. All tests give strict contradictions. ∎

    python -S search/degree30/verify_chain.py

The [checker](../search/degree30/verify_chain.py) uses the
[fourteen integer certificates](../search/degree30/chain.json.gz)
and the existing bounds from [§6 of the reverse-degree proof](51-reverse-limit.md).

## Consequence for maximal extensions

In any maximal extension, two singleton directions could only
**point into the same context**. Indeed singletons out of one
context would have to belong to the same event by the mass
budget. That event already sees at least five on its other
side by [Proposition 3.116g](52-leaf-four.md). The present
theorem rules out consecutive arrows. With only three contexts
this leaves at most two arrows.
