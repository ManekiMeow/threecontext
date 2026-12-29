# At least 28 edges between a ten and an eleven

**Theorem.** In any positive three-context GHZ realization with
$|A|=10$, $|C|=11$, there are at least 28 edges between $A,C$.
This holds in all dimensions over either field, with arbitrary
probabilities and arbitrary third context size. In particular it holds
in any triangle-free extension.

The [degree-two charges](EDGE_27.md) already give 27. To exclude
equality we adapt the [reflected flows](../../exclusions/26-reflected-flows.md).
The new test averages group sizes as variables. It needs only the two
degree sequences and small counts of incidences at a time.

## Degrees and reflection

Take 27 edges. No two events in a side have identical neighbor lists.
Such a pair would merge by adding the orthogonal weighted event
vectors and taking the union of their lists in the third context.
Merging in $A$ would give a [nine facing an eleven](../audit30/input/inputs.md).
Merging in $C$ would leave at most 26 edges between two tens, violating
[the 28-edge bound](../../exclusions/72-disjoint-four.md).

In size $n=10,11$, write $l,m$ for the numbers of events of degree
one and two respectively. Use $l+m\le4,6$ respectively by
[the ten-row bound](FIVEANY.md) and [the eleven-row bound](SIX_LOW.md).
The leaf and simplex bounds give $16l/25+8m/53\le n-9$. Start the
remaining $n-l-m$ degrees at three and distribute $27-3n+2l+m$
extra incidences in nondecreasing order. This gives four possible
sequences for $A$ and eight for $C$.

For either orientation $X,Y$ of $A,C$, let $x,y$ denote unit event
vectors with state amplitudes $\sqrt{p_x},\sqrt{p_y}$. Set $w_x=9p_x$
and define
$$
g_{xy}=\Re\langle y,(2\Pi_B-I)x\rangle\sqrt{p_y/p_x}
$$
using the full third-context projection $\Pi_B$. The reflected matrix
is a contraction. The reflection fixes the state, and on an edge the
projected product vanishes by triangle freedom. Thus
$$
\sum_y g_{xy}=1,\qquad \sum_{y\sim x}g_{xy}=-1,\qquad
w_xg_{xy}=w_yg_{yx},\qquad
\sum_x w_x\Big(\sum_{y\in T}g_{xy}\Big)^2\le\sum_{y\in T}w_y
$$
for any $T\subseteq Y$. The last bound is Bessel applied to the
reflected sum of the weighted vectors in $T$, taking real parts.

## Root labels and column counts

Fix an orientation, with degree multiplicities $P_f$ in $X$ and
$Q_e$ in $Y$. Label each root $x\in X$ by its degree $d$ and,
in the finer test only, by
$$
h=\sum_{y\sim x}(3-\deg y).
$$
Use all multisets of $d$ opposite degrees from $Q$ compatible with
the label. The number of length-two paths starting at $x$ and
ending elsewhere is $2d-h$. In the coarser test use the maximum
of this value over those multisets as an upper bound.

Group $0$ consists of $x$. Other events $v\in X$ form groups indexed
by $i=(s_i,f_i)$, their common-neighbor count with $x$ and their
degree. Use $f_0=d$. Then $s_i\le\min(d,f_i)-[d=f_i]$ and $s_i$
cannot exceed the length-two path bound. Write $m_i(x)$ for the
actual group size.

Each $y\in Y$ has a vector $c$ of counts of neighbors in these groups.
In particular $c_0$ indicates incidence, $e=\sum_i c_i$ is its degree
and $\sum_i c_i(3-f_i)$ is its finer label parameter. The checker
allows each vector meeting the following conditions.

* The counts of neighbors of each degree do not exceed the supply.
  Group $0$ contributes at most one. Every other group contributes
  at most $P_{f_i}-[f_i=d]$.
* Some compatible multiset of opposite degrees permits the indicated
  incidence or nonincidence with a column of degree $e$.
* An incident column avoids nonroot groups with $s_i=0$. A nonincident
  one avoids those with $s_i=f_i$. The sum $\sum_{i>0} c_i s_i$ does
  not exceed the length-two path bound.

The number $\sum_{i>0}c_i(s_i-c_0)$ counts the simple length-three
paths from $x$ to $y$. Indeed each penultimate event shares $s_i$
neighbors with the root and must exclude $y$ itself when incident.

## Averaging the group sizes

Within a root label let $n=\sum_x w_x$ and $M_i=\sum_x w_xm_i(x)$,
so $M_0=n$. For each vector $c$ take
$$
(u_c,z_c,b_c)=\sum_{(x,y)\text{ of type }c} w_x(1,g_{xy},g_{xy}^2).
$$
For each group take
$$
E_i=\sum_x w_x\sum_{v\in i(x)}
\left(\sum_{y\sim v}g_{xy}\right)^2 .
$$
No individual values of $m_i(x)$ are fixed. Cauchy gives
$$
\begin{pmatrix}u_c&z_c\\z_c&b_c\end{pmatrix}\succeq0,\qquad
\begin{pmatrix}M_i&\sum_c c_i z_c\\\sum_c c_i z_c&E_i\end{pmatrix}
\succeq0.
$$
The second matrix sums over root and group-member pairs, allowing
the group sizes to vary. Counting gives
$$
\begin{aligned}
\sum_{i>0:f_i=f} M_i &=(P_f-[d=f])n,&
\sum_{c:\sum c_i=e}u_c &=Q_en,\\
\sum_c c_i u_c &=f_i M_i,& \sum_c c_0c_i u_c&=s_i M_i\quad(i>0).
\end{aligned}
$$
The finer test adds $\sum_{i>0}s_i M_i=(2d-h)n$ and
$\sum_c c_0(3-e)u_c=hn$ with $e=\sum_i c_i$.
The flux sums are $\sum_c z_c=n$, $\sum_c c_0z_c=-n$.
Match the total $z_c$ in opposite orientations by both labels,
incidence and number of simple length-three paths.

Finally sum over root labels. The $n$ total nine per side. Their
total at degree $d$ is at most $P_d$ times $9/25$ for a leaf,
$19881/23425$ at degree two and one otherwise. For each degree $e$
on the opposite side the sum of $c_0u_c$ over such columns is at
most $eQ_e$. This same sum bounds the sum of $E_i$ with $f_i=e$
in the reverse orientation by the reflection inequality applied
to neighborhoods. Applied to singletons, the reflection inequality bounds the sum of $b_c$
for each opposite label by the $n$ for that label in reverse.

## Verification

Run `python3 -B -S edge_28.py`. The [checker](edge_28.py) verifies
[32 integer certificates](edge_28.json.gz), 20 coarse and 12 fine.
Each two-by-two matrix with entries $a,b;b,c$ is represented by the
Lorentz vector $(a+c,a-c,2b)$. The dual contribution is nonnegative
by Cauchy after checking cone membership by integer signs and squares.
All variables have modulus at most 100. Indeed $n\le9$, $M_i\le90$,
$u_c\le99$, $b_c\le9$, $E_i\le9\max d\le45$, and
$|z_c|^2\le u_cb_c$. The constant plus 100 times the absolute
residual sum is strictly negative in each case.
The optional command `python3 -B edge_28.py --generate` rebuilds and
checks the data with NumPy, SciPy and Clarabel.
