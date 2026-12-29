# A (7,2) event excludes all singletons

**Theorem 3.93ak (integer certificates).** Suppose a triangle-free
extension of a (10,10,10) support has an event of side degrees seven
and two. Then every side degree in that extension is at least two,
and all **other** events have both side degrees at most six.
This includes the support itself as a choice of extension, over
ℝ or ℂ in all dimensions.

## 1. Compatibility of the two neighbourhoods

Keep the notation of [Theorem 3.93ai](71-unique-seven.md).

    x in C,   H=N_A(x),   {b,d}=N_B(x),   R=B∖{b,d},
    A∖H={u,v,w},   N_A(b)={u,v},   N_A(d)={v,w}.

The two pairs are fixed even in the original extension by
[Theorem 3.93ab](53-nested-seven.md). The bounds t_x<1/2
and t_b+t_d<8/5 hold by passing to a maximal extension, since
x already has total degree nine.

Suppose there is a singleton. Its mass is at most 9/25, so it
cannot be in C or R by the above bounds and the total mass nine
in each context. Neither b nor d can see just x in C since the
neighbour of a singleton has total degree at most eight by
[Proposition 3.116c](36-leaf.md).

To apply §4 of Theorem 3.93ai **without losing a singleton in A**,
add edges from b to every C-row seeing neither u nor v, and from
d to every C-row seeing neither v nor w. This preserves triangle
freedom and changes no edge at A. It gives exactly the P,L,J,Q
pattern conditions of [Theorem 3.93af](59-path-seven.md), which
are all the maximality needed for the three endpoint tests in
§4. Thus only a singleton y in H seeing just z in R remains
possible. Add edges from y to all C-rows missing z. This too
preserves triangle freedom and leaves the P,L,J,Q conditions
intact. Now every C-row sees exactly one of y,z.

## 2. Four local tests

By [Theorem 3.93ac](55-path-exception.md), z cannot see a whole
pair of the path. Up to reversal its contacts in {u,v,w} are

    ∅,    {u},    {v},    {u,w}.

For each choice display the eight labels x,b,d,u,v,w,y,z and
apply the local projected Gram test of
[Theorem 3.93ab, §2](53-nested-seven.md) with no averaging
under permutations. The additional event has the following
possible contacts among the displayed labels.

* In A it sees x and optionally z.
* In B it sees ∅, {u}, {v}, {w} or {u,w}.
* In C it sees {b,d}, {b,w}, {d,u}, {v}, {u,w}, {u,v},
  {v,w} or {u,v,w}, together with y or z. Omit z when it
  would make a triangle with the displayed contacts.

The lists at x toward B, at b,d toward A and at y toward B
are complete. Use 2t_x≤1 and 25t_y≤9, also in each pattern
sum. A further C-row i seeing no displayed A-label has its
A-neighbourhood contained in H, so t_i+t_x≤8/5 by Proposition
3.92(b). The other tests and summation identities are unchanged.
All projections precede taking real parts.

The four systems give strict contradictions. Global uniqueness
from Theorem 3.93ai, the total-degree bound nine and the side
bound seven now give the second assertion. ∎

## Verification

    python -S search/degree30/verify_seven_singleton.py

The [checker](../search/degree30/verify_seven_singleton.py) uses
[integer certificates](../search/degree30/seven_singleton.json.gz).
Each independent variable is bounded in modulus by ten. Pattern
counts are at most nine and other variables sum at most nine
entries of modulus at most one. State–state entries are nine
times a count or a constant, never separate variables.
