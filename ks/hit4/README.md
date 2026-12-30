# Hitting three bases at a ray of support at most four

**Theorem (computer-assisted).** Consider four disjoint orthonormal bases in any finite dimension. Suppose a ray $w$ in one cover has at most four nonzero overlaps with another cover. Given **any three** further orthonormal bases contained in the union, there is a pairwise nonorthogonal transversal through $w$ hitting all three.

See also [the gap for rank-$r$ projections](gap.md), and the
[corresponding five-basis theorem at support three](../support35/README.md).

The argument uses 20 test vectors. For each of the seven bases, project the test vectors onto its rays and sum the resulting Gram matrices. This gives the same answer for all seven bases. A ray shared by several bases must contribute the very same matrix to each sum, even when it is orthogonal to $w$.

## Types

Use a unit representative of $w$, in cover $D$. Call the cover with small support $A$ and the remaining covers $B,C$. A ray is positive if it sees $w$. Index the positive $A$ rays by $a_1,\ldots,a_4$, appending empty groups with zero projection and no memberships if needed. Put $q_i=P_{a_i}w$, so $\sum_i q_i=w$.

Discard any specified basis containing $w$ or all positive $A$ rays, since every transversal through $w$ already hits it. Pad the list to length three by repetitions, using copies of $B$ for an empty list. Write $T_1,T_2,T_3$ for the resulting bases. Membership means the set of indices $l$ of the $T_l$ containing a ray. Set
$$
 I_l=\{i:a_i\notin T_l\},\qquad J_i=\{l:i\notin I_l\}.
$$
Each $I_l$ is nonempty. Up to permuting the four indices and the three bases there are 65 triples of labels, encoded by their three hexadecimal bit masks.

Classify positive rays of $B,C$ by type $t=(s_t,m_t)$, where $s_t$ is the nonempty set of indices $i$ seen by the ray and $m_t$ its membership. Necessarily
$$
 s_t\subseteq I(m_t)=\bigcap_{l\in m_t} I_l,
$$
where the empty intersection is the full index set. Give zero-weight rays on each side a separate type for each membership $m$, with allowed support $I(m)$. Allow missing types by using zero projections.

Assume no required transversal exists. Types on opposite sides are orthogonal whenever their memberships intersect. Two **positive** types $t,u$ on opposite sides must also be orthogonal if
$$
 \exists i\in s_t\cap s_u,\qquad J_i\cup m_t\cup m_u=\{1,2,3\}.
$$
Otherwise a nonorthogonal pair, $a_i$ and $w$ give the desired transversal.

## Class sums and test vectors

Write $P_t^B,P_t^C$ for the projections onto the spans of each type, and put $b_t=P_t^Bw$, $c_t=P_t^Cw$. For memberships $m\subseteq\{1,2,3\}$ define
$$
 \beta_m=\sum_{m_t=m}b_t,\qquad \gamma_m=\sum_{m_t=m}c_t .
$$
The 20 test vectors are the four $q_i$, eight $\beta_m$ and eight $\gamma_m$. Expansion of $w$ gives
$$
 \sum_iq_i=\sum_m\beta_m=\sum_m\gamma_m=w,\qquad
 \sum_{i\in I_l}q_i=\sum_{m\ni l}(\beta_m+\gamma_m).
$$

Take real inner products throughout, i.e. real parts of complex inner products. Average all scalar Gram entries over the exchange $B\leftrightarrow C$ and simultaneous permutations of the indices and slots preserving the labels. Every equation below is linear and every positive semidefinite condition is convex. Equivalently take a direct sum over these relabellings, scaling the state by the inverse square root of the number of copies. No symmetry of the original rays is assumed.

For every group of rays let its matrix be the Gram matrix of the 20 test vectors after projecting them onto its span. Each such matrix is positive semidefinite. Write $G_t$ for the matrix of type $t$ in $B$. The same type in $C$ contributes $G_t$ with the $\beta,\gamma$ labels exchanged. The code constructs $G_t$ using only the following projected vectors.

* Keep $q_i$ for $i\in s_t$, using $s_t=I(m_t)$ for zero-weight types.
* Keep $\gamma_h$ if there exists a positive type in $C$ of membership $h$ not forced orthogonal to $t$ by the rules above.
* All other projections vanish except, for a positive type, the projection of $\beta_{m_t}$, which equals the sum of the four projected $q_i$.

Test the displayed expansions against these retained vectors after projection. For a zero-weight type also impose that the sum of projected $q_i$ vanishes.

## Two more Gram matrices

For positive types define
$$
 p_t=\|b_t\|^2,\quad X_{tu}=\langle b_t,c_u\rangle,\quad
 Y_{ti}=\langle b_t,q_i\rangle,\quad Z_{ij}=\langle q_i,q_j\rangle.
$$
Here $X$ is symmetric by the exchange of $B,C$ and has zeros for every forced orthogonality. Entries of $G_t$ with row $\beta_{m_t}$ and columns $\beta_{m_t},q_i,\gamma_h$ are respectively
$$
 p_t,\qquad Y_{ti},\qquad \sum_{u:m_u=h} X_{tu},
$$
with the sum over positive types. The $q$ block of $\sum_t G_t$, now including zero-weight types, is $Z$. With $P=\operatorname{diag}(p)$ require
$$
 P-X\succeq 0,\qquad
 \begin{pmatrix}2P+2X&2Y\\2Y^T& Z\end{pmatrix}\succeq 0.
$$
These are Gram matrices of the differences $(b_t-c_t)/\sqrt2$, and the sums $b_t+c_t$ together with the $q_i$.

## Completing all seven bases

Use separate groups for each positive $A$ ray, the root $w$ and each exact membership of zero-weight rays in $A$ and in $D$.

* On any group with membership $h$, both $\beta_m$ and $\gamma_m$ project to zero when $h\cap m\ne\varnothing$.
* In $A$, $q_i$ projects only onto the group $a_i$. The sum of the four corresponding squared norms is one.
* On a zero-weight group in $D$ of membership $h$, only $q_i$ with $i\in I(h)$ can project nontrivially. The sum of the projected $q_i$ vanishes.

For each cover use all its groups. For each $T_l$ use all groups whose membership contains $l$. Impose equality of all seven matrix sums by resolution of the identity.

## Integer verification

The system consists of equations $Av=b$ and positive semidefinite blocks $M_j(v)$ linear in the variables. Each variable is an inner product of two vectors of norm at most one. For each of the 65 label triples the certificate supplies integers $y,F_j$ for which
$$
 r^T v=y^T A v-\sum_j\operatorname{tr}(F_jF_j^T M_j(v)),\qquad
 y^T b+\sum_k |r_k|<0.
$$
This contradicts $-\sum_k|r_k|\le r^T v\le y^T b$.

Run `python3 -I check.py` in this directory. The columns give the three labels, number of positive types, $y^Tb$ and $\sum_k|r_k|$. The checker uses only the standard library. The optional [build.py](build.py) searches with NumPy, SciPy and SCS. Copy the two scripts into an empty directory to regenerate the certificates.
