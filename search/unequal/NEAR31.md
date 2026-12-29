# No near-uniform (10,10,11) paradox

**Theorem.** In any real or complex three-context GHZ realization with sizes $(10,10,11)$, some event $i$ in a context of size $s$ satisfies
$$
|s p_i-1|>1/2000 .
$$
In particular, contextwise uniform probabilities are impossible in every dimension. The statement concerns actual nonzero support. No symmetry or maximality is assumed.

**Proof.** Write $A,B$ for the tens and $C$ for the eleven. Suppose all the relative deviations are at most $1/2000$. We use the [near-uniform degree and common-neighbor bounds](UNIFORM.md). In either ten the degree types, towards the other ten first, are
$$
(3,3),(3,4),(3,5),(4,3),(4,4).
$$
Every degree from $C$ is in $\{2,3,4,5\}$. If $c\in C$ sees only $x,y$ in $A$, the [two-neighbor inequality](DOUBLETON.md) gives
$$
175\ge484(p_x+p_y)+868p_c\ge(1-1/2000)(484/5+868/11)>175.
$$
Thus every degree from $C$ is at least three.

## Each degree five recovers its entire counting cost

Set $u=|E(A,B)|-30$, $v=|E(A,C)|-30$, $w=|E(B,C)|-30$. Let $P_A$ count the events of $C$ of degree five to $A$. These are now the only exceptional degrees on that side. For $b\in B,c\in C$ write $h_{bc}$ for their number of common $A$ neighbors. The earlier count used $\binom h2\ge h-1$ on nonedges. Its exact slack there is $(h-1)(h-2)/2$, nonnegative even at zero.

For every $c$ counted by $P_A$,
$$
\sum_{b\in B}h_{bc}=\sum_{i\in N_A(c)}d_B(i)\ge 5\cdot3=15.
$$
Only the at most seven nonneighbors of $c$ in $B$ can contribute, since $d_B(c)\ge3$. At least one therefore contributes $h_{bc}\ge3$, giving at least one unit of slack. These nonedges are distinct for distinct $c$.

For an unordered pair of $A$ events let $m,n$ count common neighbors in $B,C$. The revised lower bound is
$$
\sum mn =\sum_{b,c}\binom{h_{bc}}2
\ge 10+3(u+v)+n_{44}(A)+w+P_A.
$$
Subtract $\sum m=30+3u$ and $\sum n=24+3v+P_A$ and add $45$. The $P_A$ terms cancel. By [the three- and four-root upper bound](UNIFORM.md),
$$
1+w+n_{44}(A)\le L_A=\sum (m-1)(n-1)
\le n_{44}(A)+\min(n_{34}(A),n_{43}(A)).
$$
It follows that $1+w\le n_{34}(A)\le v$. Interchanging $A,B$ gives $1+v\le w$, impossible. This proves the theorem.

## Verification

Run the following from this directory. They require the standard library only.

```sh
python3 -B -S chain_bounds.py
python3 -B -S verify_shifted_hall.py
python3 -B -S robust.py
python3 -B -S doubleton.py
```

The two-neighbor inequality and the sharpened count are analytic. The common-neighbor bounds use 203 interval certificates for pairs, triples and four-root configurations. The proof makes no claim about realizations outside the stated neighborhood.
