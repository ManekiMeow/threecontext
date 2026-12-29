# Matching contacts on opposite sides of a two-edge path

**Theorem 3.93al (integer certificates).** In a maximal triangle-free
extension with a (7,2) event x, use the reverse profile (k,m,h)
of [Theorem 3.93af](59-path-seven.md). The following twelve
profiles are the only ones still possible.

| k | m | h |
|---:|---:|---|
| 0 | 1 | 2,3 |
| 0 | 2 | 2,3 |
| 0 | 3 | 3 |
| 1 | 1 | 1,2,3 |
| 1 | 2 | 2,3 |
| 2 | 1 | 1,2 |

In particular the two B-neighbours of x cannot both see five
C-events. If they share only x, neither can see five. These
conclusions hold over ℝ or ℂ in all dimensions.

## 1. The degree and mass bounds together

Use the notation of Theorem 3.93af. The two neighbours b,d of x
in B see {u,v}, {v,w} in A, respectively. Split C into x,P,L,J,Q
by the b,d contacts of its rows, with sizes 1,k,m,h,9−k−m−h.

Use the reflected model of
[Theorem 3.93ai, §3](71-unique-seven.md). Impose its upper bounds
1/2, 8/5 and 2 on t_x, t_b+t_d and t_x+t_b+t_d. Use the first
bound also on each class of row pairs. By
[Theorem 3.93ak](74-seven-singleton.md), all events except x
have both side degrees between two and six. Impose these limits
on both endpoints of each pair of rows in C∖{x} and remove
column profiles outside this range. On each side impose at most
three columns of C-degree two and at least 27 contacts with C,
using [Theorem 3.93aj](72-disjoint-four.md). The weaker edge
floor of 27 suffices here.

For columns in R=B∖{b,d} and H=N_A(x), repeat the reflected
Bessel inequality of Theorem 3.93ai with coefficient two on
the contribution of x. Indeed the projection onto a column
of the reflected f_x enters the unit-vector Bessel inequality
with coefficient 1/t_x ≥ 2. This applies both to neighbours
and to non-neighbours.

These tests exclude (0,1,4) and (2,2,2).

## 2. Matching the two incidence tables

For (0,2,4) also impose the side limits two and six and total
limit nine at u,v,w, taking their B-degrees from the local pattern
counts in R plus the known contacts to b,d.

For each z in R we know two descriptions of its neighbourhood.

* Its A-contacts p in {u,v,w} are ∅, {u}, {v}, {w} or {u,w}.
* Its C-profile D gives the counts of neighbours in x,P,L,J,Q.

Introduce a count and total mass for every compatible (D,p).
Match both margins to the two existing tables. The local Gram
for pattern p gives its count from the state–state entry divided
by nine and its mass from the state paired with the extra event.
A count a and mass c satisfy a≥0 and 3a≤44c≤44a.

The following restrictions suffice for compatibility.

1. If u is in p then D has zero in J. Likewise w forbids L.
2. If v is in p the Q count is at most |Q|−2. Indeed the at
   least two neighbours of v in C are in Q and cannot see z.
3. If v is absent from p the Q count is positive, since the
   missing edge zv needs a common C-neighbour by maximality.

With these margins the third certificate gives a contradiction.
The three excluded triples and the twelve in the table partition
the fifteen triples of Theorem 3.93af. ∎

## Verification

    python -S search/degree30/verify_opposite_contacts.py

The [checker](../search/degree30/verify_opposite_contacts.py)
uses [integer data](../search/degree30/opposite_contacts.json.gz).
The new counts and masses are bounded by eight. The existing
bounds for the coupled model apply to all other variables.
