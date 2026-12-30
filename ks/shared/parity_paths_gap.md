# Why proper cliques matter on the two parity tables

Use the notation and tables of the [restricted check](parity_paths_check.md).
Fix a triple $X$ of labels and let $x$ be one clone of $(0,X)$, numbering
the covers from 0 to 3. Let $C$ contain every clone in every cover whose
subset $Y$ satisfies $|X\cap Y|\ge2$. Two such subsets must intersect, so
$C$ is an orthogonal clique. Let $W$ be the sum of the singleton-clone
projectors in covers 1, 2, 3 with singleton label outside $X$.

The [exact calculation](parity_paths_gap.py) gives the following values
in the normalization $\tau(P_x)=1$.

| $m$ | $d$ | $|C|$ | $\tau(P_x W^2)$ | $\tau(P_x W R_C W)$ |
|---|---|---|---|---|
| 11 | 2376 | 1484 | $29/20$ | $-11162/546875$ |
| 13 | 4576 | 2736 | $13147/37500$ | $-431/150000$ |

Indeed $|C|=4[(1+3(m-3))n_3+(3\binom{m-3}3+\binom{m-3}2)n_5]$.
Put $A=3d/(n_3\binom m3)$. The clone substitution scales each trace
by $d/n_3$ because only $x$ is a fixed clone. Symmetry gives a factor
$1/\binom m3$ for fixing $X$, and the first middle singleton has three
possible covers. Thus
$$
 \tau(P_x W^2)=A(r(1,3)+2r(1,1,3)).
$$
The second singleton either repeats the first or uses a different cover
and a distinct label.

To sum the removed term, use $q=(1,1,j,t)$ for the two singleton
letters. The indicator $j$ records equal labels and $t$ equal covers.
Their covers now have $3(2-t)$ choices. The clique letter has size
$e\in\{3,5\}$ and overlap $i\in\{2,3\}$ with $X$. Its cover must avoid
the singleton covers, leaving cover 0 or $1+t$ other choices. Therefore
$$
 \tau\!\left(P_x W\sum_{y\in C}P_y W\right)=
 A\sum_{t,j=0}^1\sum_{e\in\{3,5\}}\sum_{i=2}^3
 (2-t)\left[u((3,e,i,1),q)+(1+t)u((3,e,i,0),q)\right].
$$
The orbit sums already count all subset choices with the specified
intersections. Subtracting gives the last column. This rules out the
two particular tables for the full endpoint test. Other assignments of
moments on the same graphs are a separate question.
