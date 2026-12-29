# Three pairs including a two-edge path

**Theorem 3.93am (integer certificates).** In a (10,10,10)
realization suppose three C-rows D see exactly {1,2}, {2,3}
and {4,5} in B. **No other row sees both 4 and 5.**
Thus each of the seven other rows has actual paths through
B then A from all three rows of D. The assertion holds in any
dimension over ℝ or ℂ, including in triangle-free extensions.

[Theorem 3.93ac](55-path-exception.md) already handles the first
two pairs. For the third, if some row has no actual witness from
the pair, retain the actual support and the indicated pairs, and
add both contacts at that row. This is triangle-free, so the first
assertion suffices. All three pairs in D are actual, since otherwise
one could delete an added edge and violate
[Theorem 3.93w](45-leaf-edge.md).

## 1. Four tests with grouped columns

Fix w outside D seeing both 4 and 5. On the first five columns
the mask of w (bit j−1 for j) is 24,25,26 or 29 up to symmetry,
by Theorem 3.93ac. Use the
[pivot method](72-disjoint-four.md) with I=D∪{w} and six choices
for the marked row v. Take the path reversal and the flip of
4,5, retaining the subgroup Γ preserving w's mask. Use all
masks for v on these five columns except those containing 1,2
or 2,3. There are 12,15,12,12 representatives respectively.

Group the five unnamed columns into four classes according as
they see w only, neither, both or v only among w,v. Use the
sums of f,P,T within each class as additional labels. Empty
classes have zero vectors. Retain the five C-rows I∪{v} and
these nine B-label triples in the forest Gram. A contact with
a class means contact with all of it. Two corrections matter.

* On a class X the mixed term [P_X,T_X] is free, even though
  each individual column has zero mixed term.
* Use the unit mass cap only on individual events. For the sum
  z over neighbours in the five unnamed columns of a row w or v
  seeing k named columns, use

      max(0,2−k) ≤ |z|² ≤ min(5,7−k).

  Indeed the row has degree at least three by
  [Theorem 3.93aj](72-disjoint-four.md) and at most seven by
  [Theorem 3.116p](67-no-eight.md). A set of h columns has mass
  between h−1 and h.

Include row equations, all three B-sums and the cap 14/15
on each of D as in the pivot method. Include [P_i,T_j]=0
if every B-contact of row j is also a contact of row i by
the displayed masks, including the classes. This follows
by triangle freedom. For the sums F over the five unnamed
columns and R over the five omitted rows use

    8[P_F,T_F] ≤ 4|F|²,       8[P_R,T_R] ≤ 4|R|².

These are just the two variance inequalities applied to five
individual events. Together the unnamed columns have mass at
most five.

## 2. Returning to fixed labels

Before taking any averages over the six marks, recombine the
four classes into two sums according only to incidence with w.
The resulting **seven** B-label triples are fixed as v varies.
Use the same orbit-sum equations, projected matrices on C
and normalizations as in the pivot method, replacing five
choices of mark by six.

For the projected tests on a fixed row, visibility of the
two new columns is decided by incidence with that entire
class. The three rows in D miss both classes. For projection
on v, allow both f and P labels of each class and also T_w
regardless of the five named contacts. Only apply the two
column energy bounds to the first five columns. Keep the two
row energy bounds on I. All column sums still give the state.

As in that proof the matrices are tested on restrictions,
omitting the last column's orbit sums and one surviving term
of each projected column sum. All stored variables have
modulus at most nine by Cauchy–Schwarz, since each event
sum has squared norm at most nine. For each mask the bound
on its local variables is nine times the mask's frequency.
Thus the [checker](../search/degree30/verify_path_isolated.py)
charges nine times the largest sum of absolute residuals
on one mask plus nine times the sum for the shared variables.
With the [integer data](../search/degree30/path_isolated.json.gz)
all four upper bounds are strictly negative. ∎

    python -S search/degree30/verify_path_isolated.py
