# Nested neighborhoods in unequal contexts

Consider any realization on positive events over the real or complex numbers. Use any triangle-free extension among the three contexts. The following restriction uses the actual sizes of the contexts and is independent of dimension. It strengthens the mass estimate of Proposition 3.92(c) for nested triples.

Fix a context $X$ with the other contexts $Y,Z$. If
$$
N_Y(x_1)\subseteq N_Y(x_2)\subseteq\cdots\subseteq N_Y(x_k),
$$
then the total probability and total deficit $D=\sum_{i=1}^k(1-9p_i)$ obey these strict bounds.

| Length | Mass below | Deficit above |
|---:|---:|---:|
| 2 | $8/45$ | $2/5$ |
| 3 | $17/75$ | $24/25$ |
| 4 | $4/15$ | $8/5$ |
| 5 | $3/10$ | $23/10$ |
| 6 | $1/3$ | $3$ |

In a maximal completion a missing path $x_i$–$Y$–$Z$–$x_j$ is equivalent to $N_Y(x_i)\subseteq N_Y(x_j)$. Indeed a private neighbor of $x_i$ in $Y$ must have a common $Z$ neighbor with $x_j$ by maximality, and the converse follows from triangle freedom. The inclusion order on $Y$ therefore reverses on $Z$. Equal neighborhoods may be ordered by a tie-break. In a minimum realization they cannot occur, since merging the two corresponding orthogonal weighted event vectors into their sum preserves the state and introduces no triangle.

## Consequences

The total deficit of $X$ is $|X|-9$, and every individual deficit is nonnegative. By the table there can be no chain of length four, five or six when $|X|$ equals ten, eleven or twelve, respectively. If the width is $w$, Dilworth's theorem partitions $X$ into $w$ chains. Each chain of length $k$ costs at least $2(k-1)/5$ in deficit, strictly for $k>1$. Thus a ten-event context has width at least eight and an eleven-event context has width at least seven. The better affine lower bound $(14k-18)/25$ from the table, also valid for $k=1$, excludes five chains covering twelve events, since $(14\cdot12-18\cdot5)/25=78/25>3$.

| Size of $X$ | Maximum chain length | Minimum number of events pairwise linked in both path orders |
|---:|---:|---:|
| 10 | 3 | 8 |
| 11 | 4 | 7 |
| 12 | 5 | 6 |

The final column uses a maximal completion. It is an antichain in each of the two opposite neighborhood orders. Accordingly the path conclusion here is only for the completed graph. The chain bounds themselves use no completion. In an eleven-event context with a length-four chain, every pair disjoint from the chain is good in the completion, since $8/5+2/5=2$. In a ten-event context with a chain of length three, all seven remaining events have deficit less than $1/25$, ruling out degrees one and two towards either partner by the sector bound.

## Certificate proof

Use $f_i=\sqrt{p_i}g_i$ with the positive phase convention. Write $u_i=P_Y f_i$ and $v_i=P_Z f_i$. Form the real Gram matrix $G$ of $\psi$, the $k$ vectors $f_i$, the $k$ vectors $u_i$, and the $k$ vectors $v_i$, in that order. The real part of the Hermitian inner product is used only after applying the projections.

All state products against $f_i,u_i,v_i$ equal $p_i=\|f_i\|^2$. Distinct $f_i$ are orthogonal. Orthogonal projection gives
$$
(f_i,u_j)=(u_i,u_j),\qquad (f_i,v_j)=(v_i,v_j).
$$
Finally $(u_i,v_j)=0$ whenever $i\le j$, since every $Y$ neighbor of $x_i$ is also a neighbor of $x_j$, hence is orthogonal to every $Z$ neighbor of $x_j$. This argument requires only the specified upper triangular zeros. The lower triangular entries are unrestricted.

[chain_bounds.py](chain_bounds.py) generates these zero relations $A_r(G)=0$. For each length with mass bound $\mu$, the integers $b_r$ and common positive denominator $d$ in [chain.json](chain.json) make
$$
\mu G_{00}-\sum_i G_{ii}-\sum_r(b_r/d)A_r(G)
$$
a positive definite linear functional on real Gram matrices. In the sum $G_{ii}$ refers to the $f_i$ diagonal only. Multiplying the coefficient matrix by twice $d$ times the denominator of $\mu$ clears all fractions. Fraction-free elimination verifies every leading principal minor is positive. Since $G$ is positive semidefinite with $G_{00}=1$, contraction is strictly positive. This proves the entire table.

Run `python3 -S chain_bounds.py` from the directory of this note. The multipliers were found with the small Gram SDP of the earlier `round6/d19/cert_multi.py` applied to the transitive orientation, with a different choice of thresholds. Verification is independent and uses only the Python standard library. No support graph search is involved.
