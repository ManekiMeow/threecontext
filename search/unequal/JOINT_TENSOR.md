# Tensor tests across all three contexts at no new coordinates

[Implementation](joint_tensor.py) and [direct integer checks](control_tensor.py).
Use after the [spectral rows](JOINT_SPECTRAL.md). Work with arbitrary
probabilities, real or complex events, any dimension, and the same
size-dependent frame bounds. No maximum or minimum degree is required.

## Why these products

For each event use a unit vector $g_i$ phased toward the state.
If $K,L$ are positive semidefinite Hermitian kernels on the events,
and $U,V$ are classes, the following real class matrix is PSD.
$$
B_{UV}=100\operatorname{Re}\sum_{i\in U,\ j\in V}
             K_{ij}\overline{L_{ij}}.
$$
Indeed, for Gram columns $u_i,v_i$ of $K,L$ take the vectors
$10\sum_{i\in U}u_i\otimes\bar v_i$. Equivalently for two PSD
operators $R,T$ with entries taken between $g_i,g_j$, use the
Hilbert–Schmidt Gram of
$10 R^{1/2}\big(\sum_{i\in U} g_i g_i^*\big)T^{1/2}$.
The product comes **before** the sums and averaging. No product
of conditional means occurs.

Write $J=\psi\psi^*$, $E=I-J$, $P_X$ for a full context projection
and $A_X=P_X-J$. Let $H$ be the [frame cap](SPECTRUM.md)
on $20\sum_X A_X$ off the state. Use every pair with repetition
of these eight kernels.

* Use the entries on $g_i,g_j$ of each $A_X$ and each $I-P_X$.
  Omit classes of $X$ for the latter because its columns vanish.
* Use the entries of $HE-20\sum_X A_X$.
* For events of source contexts $x,y$ use
  $(H1_{x=y}-20)\langle g_i,E g_j\rangle$.
  Indeed for $v_x$ in the range of $A_x$ the frame cap gives
  $20\|\sum_xv_x\|^2\le H\sum_x\|v_x\|^2$ by the adjoint
  of the analysis operator. Take arbitrary linear combinations
  of $E g_i$ within each source.

## Additional same-source tests

Let $S=2\sum P_X-3I-3J$. On events in a fixed source $X$ of
size $a$ also use
$$
M_{ij}=\langle Sg_i,Sg_j\rangle,\qquad
N_{ij}=(a-9)\langle g_i,E g_j\rangle-M_{ij}.
$$
Indeed $M$ is PSD with trace $a-9$ and annihilates the coordinate
vector of the state. Its diagonal is $1-9p_i$ by triangle freedom.
Thus $N$ is PSD too. For a ten this bounds $M$ by the orthogonal
projection off the state.

Retain the three products among $M,N$ and their products with the
first seven operator kernels above and with $J$, omitting the zero
partner $I-P_X$. Take one representative of each distinct source
size greater than nine. There are 17 more Grams per such size.

## Existing entries

Use the real quadratic data from the [pair moments](JOINT_SPECTRAL.md).
For the same source with unused projections $B,C$ take the list
$$
\sqrt{p_i p_j},\qquad \langle g_i,g_j\rangle,\qquad
\langle g_i,Bg_j\rangle,\qquad
\langle g_i,Cg_j\rangle,\qquad M_{ij}.
$$
For $i=j$ this is $p_i,1,q_B,q_C,1-9p_i$, whose products are root
moments. For distinct events the second entry vanishes. The others
have their real product matrix in the same-source spectral block.
In particular
$$
100\sqrt{p_i p_j}\operatorname{Re} M_{ij}
=400\operatorname{Re}\big(\langle B f_i,C f_j\rangle
                       +\langle C f_i,B f_j\rangle\big)-900p_i p_j .
$$
For distinct sources take just $\sqrt{p_i p_j}$, the direct overlap,
and the overlap via the remaining projection. The product of the
last two vanishes. Their squared moduli use the edge square and
nonedge norm, respectively. All full projections in the kernels
reduce to the direct overlap if either endpoint has that source.

The classes specify source and degrees in physical label order.
Average uniformly over size-preserving permutations and sum using
multipliers $a$, $a(a-1)$ and $ab$ for repeated, distinct same-source,
and cross-source events. The default grouping clips each degree
to $[2,4]$ with `joint_tensor.apply(s, mode="side")`.
Use `mode="four"` for only the two indicators of degree at least
four or `mode="full"` for exact degrees. Use `charges=False`
to skip the same-source tests. Run **python3 -B -S control_tensor.py**
for direct vector comparisons and PSD checks on H33 and its
two labelled refinements in all three modes.
