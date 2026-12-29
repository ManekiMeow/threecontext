# At most one (7,2) event in the entire support

**Theorem 3.93ai (integer certificates).** In a (10,10,10)
realization, at most **one event among all thirty** can have
side degrees seven and two, in either order. If x in C is such
an event and the side of degree two is B, then no other event
in C or B has a side degree of seven. In particular these
statements hold within every triangle-free extension, over
ℝ or ℂ in all dimensions.

## 1. Local inequalities

Take a maximal extension. Any (7,2) event keeps its contacts
by [Theorem 3.93m](34-strict-total.md). Likewise a (7,1)
event can only stay (7,1) or become (7,2) by
[Theorem 3.116p](67-no-eight.md). Write

    N_A(x) = H,    N_B(x) = {b,d},     R = B∖{b,d},
    N_A(b) = {u,v},    N_A(d) = {v,w}.

This uses [Theorem 3.93ab](53-nested-seven.md). Use t_i=9p_i,
so every event has mass at most one, the ten masses sum to
nine and each subset of n events has mass at least n−1.

We prove the following local bounds in §3.

1. t_x < 1/2.
2. t_b+t_d < 8/5 and t_x+t_b+t_d < 2.
3. If an end u or w has seven C-neighbours, its mass exceeds 1/2.
4. If t_b+t_d ≥ 3/2, then **no member of H sees two or seven
   events of C**. In fact only the reverse profile (0,3,3) of
   [Theorem 3.93af](59-path-seven.md) can then occur.

## 2. Passing from one event to all thirty

No other event of C can have degree seven on either side.
Indeed such an event would either satisfy bound 1 or be a
singleton with mass at most 9/25. Its mass plus t_x must be
at least one.

**No degree seven in B.** The columns b,d have at most five
C-neighbours by Theorem 3.93af. If y in R had degree seven,
then t_y+t_b+t_d ≥ 2. Bound 2 gives t_y > 2/5, ruling out
a singleton. Hence y is a second (7,2) event and t_y < 1/2.
This gives t_b+t_d > 3/2.

* If y sees seven events of C, it misses x. By Theorem 3.93ab
  its two A-neighbours see two C-events each and together cover
  all three missed events, including x. One therefore lies in H
  and sees two C-events, violating bound 4.
* If y sees seven events of A, write e,f for its two
  C-neighbours. Neither is x. The triples y,b,d and x,e,f
  each have mass at least two. Regrouping as x,b,d and y,e,f
  gives a total strictly less than four by bound 2 twice.

**No (7,2) event in A.** Suppose y in A is a second such
event. It cannot have its degree-two side in C, by the result
just proved applied to y. Hence x,y both see two events of B.
Let e,f be the B-neighbours of y.

* If {b,d}={e,f}, both b and d see just two C-events by
  Theorem 3.93ab at y. They share x, so their C-union has
  size at most three, contradicting Theorem 3.93af at x.
* If the pairs meet in one event, y is an end u or w.
  It sees seven in C, contradicting bounds 1 and 3.
* If they are disjoint, the four masses sum to at least
  three. Exchange x,y if necessary so that t_b+t_d ≥ 3/2.
  Since y sees neither b nor d, it is in H. It sees seven
  events of C, violating bound 4.

This proves the theorem given the local inequalities.

## 3. Proving the four bounds

Use the six fixed labels x,b,d,u,v,w and their local tests of
[Theorem 3.93af](59-path-seven.md), including the exclusions of
the two complete pairs at any other B-event. As there, a
Gram entry for a pattern p in C means a **sum** over all rows
other than x with that pattern of contacts with b,d,u,v,w.
Write G for the Gram on the fixed labels and their projections.
All projections precede taking real parts.

For bounds 1–3 no reverse counts are needed.

* To prove bound 1, assume 2t_x≥1. Either no other C-row sees
  both b,d, or at least one does. In the first test set the
  count of that pattern to zero. In the second subtract G
  from its fixed-label Gram sum and require the difference
  positive semidefinite. The only possible pattern in question
  is {b,d} since the two columns cover u,v,w.
* For bound 2 use the two reversed inequalities separately.
* For bound 3 assume 2t_u≤1 and sum the fixed-label entries
  on the patterns meeting u. Set the sum equal to 7G.
  The other end follows by relabelling.

Each test gives a strict contradiction.

For bound 4 take the fifteen remaining triples (k,m,h) of
Theorem 3.93af, with m≤h, and impose 2(t_b+t_d)≥3.
In twelve cases just fixing the reverse counts in the local
model gives a contradiction. Use the coupled model of that
theorem with the following additions for (0,2,3), (0,3,3)
and (1,2,2). **Only for (0,3,3)** require also that the count
of H-columns seeing two or seven C-events is at least one.

Discard columns of C-degree eight by Theorem 3.116p. No
H-column sees only x, since x has total degree nine and a
singleton's neighbour has total degree at most eight by
[Proposition 3.116c](36-leaf.md).
In R, if a column sees
no Q-row it must see at least one L and at least one J.
Indeed it must then see v by maximality, so it misses both
ends by [Theorem 3.93ac](55-path-exception.md). The common
C-neighbours witnessing those misses must lie in J and L.
Here the row groups P,L,J,Q are exactly as in Theorem 3.93af.

**Reflected column test.** At a column z of A or B reflect
the C-vectors in the opposite context O of that pair, using
2Π_O−I. Apply Bessel at z, with the factor 3/2 at x because
t_x≤2/3 by the sector bound. The adjacent terms contribute
the usual projected energies E_i. Among the m non-neighbours
in group i, the contribution is at least

    (4/m) |P_z Π_O X_i|²,

where X_i is the full group sum and P_z projects onto z.
The projection of each adjacent term here vanishes by triangle
freedom, so this follows from Cauchy. Omit the term for m=0.
Sum by column profile, clearing denominators by a common multiple.
The energies and the final square are in the column table of
[the nested-case proof](53-nested-seven.md).

**Reflected partners.** In the simultaneous partner test of
the same proof keep the first list of vectors unchanged.
Reflect the second list of partner sums, including the two
individual rows, by 2Π_A−I. In a separate block use 2Π_B−I.
These transformations preserve inner products within the
second list. The mixed entries use the available pair data,

    [U,(2Π_O−I)Z] = 2[U,Π_O Z] − [U,Z].

Sum over the first row as before and omit the state. This
gives two further positive semidefinite blocks per nonempty
group. The three tests all give strict contradictions. ∎

## 4. Where could a singleton be?

In a **maximal** extension with this (7,2) event, the only
possible singleton is a member of H pointing to a member of R.

* In C, bound 1 excludes any other mass at most 9/25. In B,
  neither b nor d is a singleton, and bound 2 excludes any
  such mass in R.
* In H a singleton toward C would point to x, whose total
  degree is nine. A singleton toward B must point into R by
  triangle freedom.
* Three more local tests exclude singletons at u,v,w. For u
  or v seeing just one in C, impose mass at most 9/25 and
  equate the sum of fixed-label Grams on C-patterns containing
  that column to G. For u seeing just b in B, impose the same
  mass bound and set the total count of R-patterns containing
  u to zero. The end w follows by relabelling, and v already
  sees b,d.

There is at most one such singleton by
[Theorem 3.93w](45-leaf-edge.md).

## Verification

Run the [checker](../search/degree30/verify_unique_seven.py)
with the [integer data](../search/degree30/unique_seven.json.gz).

    python -S search/degree30/verify_unique_seven.py
    python -S search/degree30/audit_path_seven.py

The checker tests all 23 strict inequalities using the scalar
bounds from the nested-case proof. The additional tests use
existing entries only. The optional second command tests the
identities and directly evaluates the reflected partner blocks on
indefinite Hermitian examples. This is separate from the exact
integer verification.
