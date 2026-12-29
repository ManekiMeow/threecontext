# Comparable neighbourhoods and four available columns

**Theorem 3.93s (integer certificates).** Between two positive
ten-event contexts C and B, if three C-rows see at most four
B-columns, they see exactly four. Their neighbourhoods form an
**antichain**, with all three sizes in {2,3}. The result holds in
any dimension over ℝ or ℂ with arbitrary third context A, also
after adding allowed edges in a triangle-free extension.

Consequently any four-column neighbourhood contains at most one
other row's neighbourhood. A two-column neighbourhood is contained
in at most one three-column neighbourhood. Indeed, two three-sets
containing the same two-set would have union of size at most four.

In particular, opposite a (6,3) event in (10,10,10), label the
four unused columns 1 through 4. Up to relabelling, the only
possibilities left for the three rows are

    {1,2}, {1,3}, {1,4}        or        {1,2}, {2,3}, {3,4},
    {1,2}, {1,3}, {2,3,4},
    {1,2}, {1,3,4}, {2,3,4},
    {1,2,3}, {1,2,4}, {1,3,4}.

Each list also applies to the actual neighbourhoods even if the
(6,3) event was specified in an extension. These are necessary
conditions only. [Theorem 3.93t](42-degree-two-star.md) subsequently
excludes the star at the start of the first line.

## The comparable cases

[Strict triple expansion](35-three-hall.md) and
[the leaf argument](39-leaf-triples.md) give exactly four columns
and minimum row size two, even in the actual support. Equal
neighbourhoods are impossible. Merging such rows, as in
[Proposition 3.14](04-support-structure.md), would create a positive
nine-event context with a ten-event partner. This applies also
in a triangle-free extension.

Encode a row by the sum of 2^(j−1) over its contacts on the four
columns. If there is a full row, the other two have sizes (2,2),
(2,3) or (3,3). Up to relabelling the row codes are

    (3,5,15), (3,12,15), (3,7,15), (3,14,15), (7,11,15).

Otherwise a comparable pair must have sizes two and three. If the
third row also has size two, it meets or misses the first two-set,
giving (3,5,11) or (3,12,7) after relabelling. If the third row
has size three, it either contains the two-set or misses one member
of it, giving (3,7,11) or (3,7,14).

## Integer tests

Use [the forest Gram matrix](37-forest.md) on the rows and four
columns, with the three stated row-sum equations. The five full-row
cases and (3,7,11) are excluded directly. For the other three cases
consider an additional row meeting column 1. Its contacts on the
four columns form one of the eight odd codes 1 through 15. Use
no row-sum equation for this row, which may have other neighbours.

* For (3,5,11) and (3,12,7), all eight codes are excluded. This
  leaves column 1 confined to the original rows.
* For (3,7,14), all codes except 9 are excluded. Two extra rows
  with code 9 are also impossible. Thus column 1 is confined to
  the original rows and at most one extra row with code 9.

In each remaining case add the column equation

    t₁ = ∑_{i adjacent to column 1} [f_i,f₁].

Here 1 denotes the column. This gives a contradiction in all four
final cases. The disjoint-support equations of the forest matrix
apply throughout. Whenever two displayed rows have disjoint
contacts on the four columns, at least one of the rows is confined
there, since the only two extra rows used together both see column 1.

The [integer data](../search/degree30/comparable_triples.json)
give 34 positive definite matrices, of orders 22, 25 and 28.
For each, tr(MG) equals a positive multiple of the forest expression
D≤0 modulo the indicated sum equations. As |ψ|²=9 this is impossible.
The [checker](../search/degree30/verify_comparable_triples.py)
verifies all leading principal minors and coefficient identities. ∎

    python -S search/degree30/verify_comparable_triples.py
