# Five neighbors cost a small probability

**Result.** In any real or complex three-context GHZ realization, let $c$ be an event in $C$. Suppose

* every event of $A$ has probability at least $991/10000$,
* every $B$-neighbor of $c$ has probability at least $991/10000$,
* $p_c\ge 9/100$.

Then $c$ has at most four neighbors in $A$. This works on positive support or any triangle-free extension. No maximality or dimension assumption is needed. There is no condition on the other probabilities in $C$, nor on $B$ outside the indicated list. In particular it applies when the probabilities in the two tens and in the eleven are within relative error $9/1000$ of their context means.

## Inequalities valid at arbitrary probabilities

Write $b_1,\ldots,b_k$ for all $B$-neighbors of $c$, and suppose for now that $k=2$ or $3$. Group $A$ and $C\setminus\{c\}$ separately by the exact subsets of marks $b_i$ to which each event is adjacent. Let $A_M,C_M$ be sums of weighted event vectors $f_i$ of the corresponding cells, indexed by nonempty masks $M\subseteq\{1,\ldots,k\}$. A cell with no events has sum zero. Write $a_M=\|A_M\|^2$, abbreviating masks by strings of indices, for example $a_{12}$ for the mass of precisely those events in $A$ meeting marks 1 and 2 only. Put
$$
q=1-\sum_{M\ne\emptyset} a_M,\qquad u_i=p_{b_i},\qquad U=\sum_i u_i,\qquad w=p_c.
$$
Thus $q$ is the mass of $A$ outside the union of the marks' neighborhoods. In particular $q\ge\sum_{a\in N_A(c)}p_a$ by triangle freedom.

The following six inequalities use no bounds on the probabilities. In each row impose only its indicated $k$ and empty cells. Each decimal represents an exact rational number.

| $k$ | Empty $A$ cells | Expression | Strict upper bound |
|---:|---|---|---:|
| 2 | none required | $5w+3U+q$ | 1.535 |
| 3 | none required | $3w+10U+2a_{123}+3q$ | 4.925 |
| 3 | $2,3,123$ | $6w+7u_1+3u_2+3u_3+q$ | 2.32 |
| 3 | $12,3,123$ | $2w+3U+q$ | 1.55 |
| 3 | $3,123$ | $11w+15u_1+15u_2+31u_3+4a_1+4a_2+3a_{12}+7q$ | 11.592 |
| 3 | $23,123$ | $w+3u_1+9u_2+9u_3+a_1+2q$ | 3.25 |

Take ten times the real Gram matrix of
$$
\psi,\quad f_{b_1},\ldots,f_{b_k},\quad f_c,\quad (A_M)_M,\quad (C_M)_M .
$$
Each diagonal equals the product with the state, and the state diagonal is ten. Distinct marks are orthogonal. Cells on the same side are mutually orthogonal. Cells on opposite sides are orthogonal if their masks intersect by triangle freedom. Each mark is orthogonal to the cells missing its index. The vector $f_c$ is orthogonal to every cell, by triangle freedom on the $A$ side and by the separation of $c$ from the $C$ cells. All remaining products are free, subject to the state sums
$$
\begin{aligned}
\sum_{i=1}^k (f_{b_i},f_c)&=w,\\
\sum_M(f_{b_i},A_M)&=u_i,\\
(f_{b_i},f_c)+\sum_M(f_{b_i},C_M)&=u_i,
\end{aligned}
$$
where $(\cdot,\cdot)$ denotes the real part before scaling. The first equation is why we split off $c$ even if other events in $C$ also meet all marks.

[nofive.py](nofive.py) checks [six integer contradictions](nofive.json.gz) by the residual method of [MODEL.md](MODEL.md), with matrix orders from ten to nineteen. For each row the sole scalar inequality assumes its expression is at least the displayed bound. Every coordinate has magnitude at most ten, since each displayed vector has norm at most one. Run `python3 -B -S nofive.py`. The two- and three-mark arguments need no prior exclusion of any pair type.

## Applying the inequalities

Use $L=991/10000$. Suppose $d_A(c)\ge5$, so $q\ge5L$. The state sum gives $k>0$, and the [leaf bound](../audit30/input/inputs.md) rules out $k=1$. If $k\ge4$, the two neighbor masses $x,y$ of $c$ are at least $5L,4L$. Their remaining mass $1-x-y$ is the smallest of the three. Thus the reciprocal sum increases with either neighbor mass. But
$$
p_c\left(\frac1x+\frac1y+\frac1{1-x-y}\right)
\ge\frac9{100}\left(\frac1{5L}+\frac1{4L}+\frac1{1-9L}\right)>1,
$$
contradicting the sector bound. Hence $k=2$ or $3$.

Use row one for two marks. For three marks proceed as follows, freely permuting the marks.

* If the triple cell in $A$ is occupied, use row two.
* Otherwise the triple cell is empty. If zero or one singleton cell is occupied, take cells $2,3$ empty and use row three.
* If exactly two singleton cells are occupied, label them $1,2$. When cell $12$ is empty use row four. When occupied use row five.
* If all three singleton cells are occupied, at least one pair cell must be empty since $11L>1$ and at least five events lie outside the covered cells. Label that pair $23$ and use row six.

All cell masses with positive coefficients in the chosen inequality are at least $L$. Substituting these lower bounds, $u_i\ge L$, $q\ge 5L$ and $w\ge 9/100$ exceeds the six respective upper bounds by at least $(51,27,38,174,17,112)/10000$. This contradiction proves the result.

**Corollary for a one-percent interval.** One can instead require the probabilities in $A$ to lie in $[.099,.101]$, with $u_i\ge.099$ and $w\ge.09$. This includes relative error at most $1/100$ in each of the contexts $(10,10,11)$. The sector and leaf steps still hold with $L=.099$. The six direct margins times $10000$ become $(40,-20,20,160,-90,80)$. In row two, at least six events in $A$ contribute to $q+a_{123}$, so at most four remain. Thus $q+a_{123}\ge 1-4(.101)=.596$, an improvement of $.002$ over $6L$, adding $40$ to that margin. In row five, at least eight events contribute to $q+a_1+a_2+a_{12}$. Their mass is at least $1-2(.101)=.798$, improving $8L$ by $.006$ and adding $180$ to the margin. Both contradictions follow.
