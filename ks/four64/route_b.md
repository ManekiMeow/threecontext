# A Route B Kochen–Specker set in dimension 192

**Theorem.** Four real orthonormal bases in dimension 192 have
pairwise nonorthogonal transversals, every one of which misses
a single specified orthonormal basis in their union.

## Construction

Use the [dimension-64 construction](README.md) with masks
$A=000,B=110,C=101,D=011$, writing $A_t,B_t,C_t,D_t$ for its
vectors with $t=(a,b)$. The label involution
$$
 \sigma(a,b)=(a,b+e_1)
$$
preserves the set of contacts of a $C$ vector with the $D$ basis.
Indeed the two masks agree at coordinate 3, and the first coordinate
of $\Delta_3\pi$ is zero. Thus when two terms survive the sum over
$x$ in (2), either both signs change or neither does.

Take three orthogonal copies of the 64-dimensional space, numbered
$0,1,2$. Superscripts indicate the copy. In copy 1 relabel the
$C$ basis by $\sigma$, so $C_t^1$ denotes a copy of $C_{\sigma(t)}$.
Use the following four new bases, letting $t$ range over the 64 labels.

| Cover | Unmixed vectors | Mixed vectors |
|---|---|---|
| First | $A_t^0$ | $(A_t^1\pm A_t^2)/\sqrt2$ |
| Second | $B_t^1$ | $(B_t^0\pm B_t^2)/\sqrt2$ |
| Third | $C_t^2$ | $(C_t^0\pm C_t^1)/\sqrt2$ |
| Fourth | none | $\sum_{j=0}^2 R_{sj} D_t^j$ for $s=0,1,2$ |

Here $R=2J_3/3-I_3$, with $J_3$ all ones. It is orthogonal, all
its entries are nonzero and the three transformations in the first
three covers are ordinary two-dimensional Hadamard transformations.
This proves orthonormality. Distinct covers give distinct rays
because their sets of occupied copies differ.

## Why one basis blocks everything

The 192 unmixed vectors in the first three covers constitute a
basis $L$. Suppose a contacting transversal uses any one of these
unmixed vectors, in copy $j$. Every chosen vector must then have
a component in that copy. The chosen vectors in the first three
covers contact each other through copy $j$ alone, since each pair
of those covers has at most one occupied copy in common for any
two contacting choices.

The fourth vector is made of copies of a single $D_t$. For each of
the first three choices to contact it, the corresponding underlying
ray must contact $D_t$ in at least one occupied copy. Its contact
status is the same in all its occupied copies, by the property of
$\sigma$ for $C$ and by identical labelling for $A,B$. In particular
it contacts $D_t$ in copy $j$. The four components in that copy
would give a contacting transversal in dimension 64. This is
impossible. Thus every transversal misses $L$.

## A surviving transversal

Write $o=(0,0)$ and $p=(0,e_1)$. Choose the plus signs in the
first three covers at labels $p,o,o$ respectively. Choose $s=0,t=o$
in the fourth. In the first three covers the pairwise tests reduce
to $A_p,B_o$ in copy 2, $A_p,C_p$ in copy 1 and $B_o,C_o$ in
copy 0. All three are contacts by (2). The fourth choice contacts
each as well. In the order of the four covers the unnormalized
vectors, scaled by $8\sqrt2,8\sqrt2,8\sqrt2,24$ respectively, have
Gram matrix
$$
 \begin{pmatrix}
 128&16&16&64\\
 16&128&16&16\\
 16&16&128&16\\
 64&16&16&576
 \end{pmatrix}.
$$

The [independent integer check](verify_b.py) constructs all 768
vectors and counts **98,304** contacting transversals. None meets $L$.
