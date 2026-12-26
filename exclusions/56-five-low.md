# At most four rows of side degree two

**Theorem 3.93ad (integer certificates).** In a pair of positive ten-event
contexts C,B, **at least six rows of C see at least three columns of B**.
This holds for any size of the third context A, over ℝ or ℂ in every
dimension, and in any triangle-free extension.

The [singleton theorem](45-leaf-edge.md) handles any direction with
a row of degree one. In the remaining case suppose five rows D have
degree two. Draw their neighbourhoods as edges on B. By the
[forest theorem](37-forest.md) and [path bound](43-degree-two-path.md)
the only two cases are

    221  :  {1,2}, {2,3}, {4,5}, {5,6}, {7,8},
    2111 :  {1,2}, {2,3}, {4,5}, {6,7}, {8,9}.

Each other row has degree at least three, since six rows of degree
two are impossible. Write U for the n=8 or 9 displayed columns.

## 1. A row of maximum remaining mass

Use [the forest notation](37-forest.md), with
[v,w]=9 Re ⟨v,w⟩ and t_i=|f_i|². Take w of largest mass among
the five remaining rows. Their average gives

    J = |ψ|² − ∑_{i in D} t_i − 5t_w ≤ 0.

We will contradict this by proving **J>0 for every possible row w**.
The key is to retain all the projection vectors of the columns, even
though no column equation is used.

Use the forest matrix G on the six rows D∪{w} and the columns U,
including P_i=Π_A f_i and T_i, the projection onto the opposite
context B or C. Use the five row equations at D. The remaining four
rows give the usual forest inequality

    D₆ = 5|ψ|² − 13∑_{i in D∪{w}} t_i
                       + 8∑_{i≠j in D∪{w}} [P_i,T_j] ≤ 0.

All the fixed rows are confined to U. Thus rows with disjoint
contacts on U still have orthogonal T-vectors. For w no confinement
is assumed unless specified.

## 2. Selecting the test

* If w sees both columns of any pair, take that pair only, up to
  the two choices of edge type, in a path or isolated. Allow an
  arbitrary overlap of w with every other column in U, **and**
  a free projected overlap [P_w,P_j] there. The two flexible tests
  for each forest are coded by the negative of the row number in D.
* Otherwise, on a path of two edges, w can have no contact, one
  end contact, the middle contact, or both end contacts, up to
  reversal. On an isolated pair it has zero or one contact.
  Order equal components by these types. Omit a pattern if even
  with all 10−n unlisted columns its degree is below three.

These are 2+19 patterns for 221 and 2+12 for 2111. Except for
the following two patterns no further information at w is needed.
In the first suppose w meets {1,3,7} of U, in the second {4,6,8}
of U. Their bit codes, with column 1 of weight one, are respectively
69 and 168. Split by the number h of unlisted neighbours of w.

* If h=0, use the row equation at w on U.
* If h=10−n, then t_w equals the sum of [P_w,f_j] over the
  non-contacts j in U. Indeed [P_w,ψ]=t_w, and all unlisted
  columns are contacts so give zero by triangle freedom.
* For 221 with h=1 append z, the single unlisted neighbour vector,
  to G. Use the row equation at w including z. The entries are as
  in the [two-edge witness proof](50-path-cover.md). Namely
  [ψ,z]=|z|², [T_i,z]=[f_i,z] on all six rows, [f_i,z]=0 on D
  and U, and [P_w,z]=0. Use 0≤|z|²≤1 and
  |z|²+∑_{j in U}t_j≥8 from the cap on the one omitted column.

## 3. Integer verification

The [data](../search/degree30/five_low.json.gz) give 23+15 positive
definite integer matrices M. For each, let E be the list of row
equations with zero right side. Let H consist of the nonpositive
forms D₆, 9t_i−|ψ|² on displayed events, and the extra bounds at z
when used, likewise homogenized using |ψ|²=9. The
[checker](../search/degree30/verify_five_low.py) verifies the
coefficient identities and all leading principal minors, with
integer weights b and nonnegative integers c,p_j:

    0 < tr(MG) + ∑ b_i E_i = c J + ∑ p_j H_j ≤ 0.

This contradiction proves the claim. ∎

    python -S search/degree30/verify_five_low.py

## Consequence for the propagation question

Call a column private if it sees exactly one row of side degree at most
two. If there are k degree-two rows and no singleton, let p count the
two-edge components. The number of private columns is exactly 2(k−p).
For k=1,2,3,4 the lower bounds are therefore 2,2,4,4 respectively.
A singleton instead gives one private column, by Theorem 3.93w.

In particular, for a direction with a low row, it would suffice to
prove that the number of private columns is **strictly smaller** than
the number of low rows. This is a weaker target than requiring every
column meeting a low row to meet another. Either statement, if proved
in every direction of a maximal extension, would contradict
[Theorem 3.93j](31-minimum-side-degree.md) in (10,10,10). Neither
follows from the count above.
