# When four rows have side degree two

**Theorem 3.93ag (integer certificates).** Suppose four rows D in C
have exactly two B-neighbours each, between positive ten-event
contexts C and B. **No other row sees any of the four pairs in
full.** In particular every other row w in C is joined to each
d in D by an actual path d–B–A–w. This holds in every dimension
over ℝ or ℂ with A of arbitrary size, including for triangle-free
extensions with the indicated four pairs.

The pairs must already be actual since a singleton excludes all
degree-two rows and two singletons are impossible. Once the first
assertion is proved, a missing path would allow adding both
contacts of d to w, contradicting that assertion. In a maximal
extension the A-neighbourhoods of all four rows are incomparable
with those of the six remaining rows. Indeed, any inclusion on A
forces the reverse inclusion on B by maximality, and the other
six rows have at least three B-neighbours.

## 1. Averaging over one outside row

By the [four-row bound](56-five-low.md) and the [exclusion of
two paths](57-two-paths.md), it suffices to consider

    211    {1,2}, {2,3}, {4,5}, {6,7},
    1111   {1,2}, {3,4}, {5,6}, {7,8}.

Write U for the n=7 or 8 named columns and W=C∖D. As in the
two-path proof, retain one row w in W and average over its six
possible identities. Use the group Γ permuting isolated pairs
and reversing any of the components, of order 16 or 384. For w
choose a canonical representative of its contacts on U.

* On the path, if present, there are six types as before.
* On an isolated pair take no contact, the first, or both. Sort
  these types across the isolated pairs.

Discard only masks M with |M|+10−n<3, since w has at least three
B-neighbours. There are 36 or 14 masks respectively.

For each mask M use the same local G_M and H_M as in
[the two-path proof](57-two-paths.md), with precisely these changes.

* Replace the upper bound four on |z|² by 10−n for the unlisted
  neighbour sum. Use the column variance inequality on the
  remaining 10−n columns.
* Average f_w,P_w,T_w against the state and the three types of
  vector sums over **each** vertex orbit on D or U.
* Use all the same projected labels and energy bounds. For
  projections onto D include one positive semidefinite test per
  row orbit. Store these entries as averages over Γ, clearing
  denominators by multiplying the system by |Γ|.

## 2. A positive semidefinite test for occurrence

Call a mask bad if it contains one of the four pairs. Let b be the
number of rows of W with bad masks. Let F_M be G_M restricted to
the state and the triples of vectors at D and U. By construction
each G_M sums over the rows with this mask and divides by six.

If b≥1, the following matrix is positive semidefinite:

    ∑_M (6·1_{M bad} − 1) ∑_{g in Γ} g F_M.

Indeed, summing over the relabellings removes the dependence of
the fixed Gram on how a row was brought to canonical form. Each
of the six rows contributes the same fixed Gram summed over Γ,
divided by six, before the weight 6·1−1. The displayed matrix
therefore equals b−1 times that summed fixed Gram.

Use this matrix on the following lists. For any event sum or
difference include all three corresponding vectors f,P,T.

1. The state and sums over each vertex orbit.
2. When present, the difference of the two path rows and the
   difference of the two end columns.
3. For the first two isolated pairs, the difference of their
   rows and the difference of their two column sums.
4. The difference of the columns of the first isolated pair.

These are restrictions of a positive semidefinite matrix. No
decomposition theorem or multiplicity assumption is needed.

## 3. Verification

The [integer data](../search/degree30/four_antichain.json.gz)
give nonnegative combinations of these tests and arbitrary
multipliers for equations. As before all scalar variables have
modulus at most ten, since the four fixed ray projections are
stored as averages. The [checker](../search/degree30/verify_four_antichain.py)
finds a strictly negative upper bound in both cases, contradicting
b≥1. Thus b=0 as claimed. ∎

    python -S search/degree30/verify_four_antichain.py
