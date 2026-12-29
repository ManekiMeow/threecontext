# A larger forbidden interval for 31 events

**Theorem.** In any three-context GHZ realization on positive events of sizes $10,10,11$, some probability $p$ in a context of size $s$ satisfies
$$
|s p-1|>1/200 .
$$
This strengthens [the first interval exclusion](NEAR31.md) tenfold. The argument works in every dimension over either field. We may complete the cross-context support to a maximal triangle-free graph, allowing extra edges with zero product. The probabilities are unchanged.

## Degrees and intersections

Assume all deviations are at most $1/200$. Call the tens $A,B$ and the eleven $C$. A type $de$ in a ten records the degree $d$ to the opposite ten and $e$ to $C$. By the [leaf bound](../audit30/input/inputs.md) and [simplex inequality](SIMPLEX.md) each degree out of a ten is at least three. For degrees $i,j$ from size $a$ into sizes $b,c$, the masses $x,y$ of the two lists lie in the relative intervals about $i/b,j/c$. The [sector bound](../audit30/input/inputs.md) requires
$$
\frac{199}{200a}\left(\frac1x+\frac1y+\frac1{1-x-y}\right)\le1.
$$
All three denominators are positive. At the minimum any masses free to vary coincide, so it suffices to assign each of $x,y$ to its lower endpoint, upper endpoint or free status and divide the remaining mass equally among the free coordinates including the third. The possible types in a ten are contained in
$$
33,34,35,43,44,53 .
$$
Degrees out of $C$ are between two and five. By the [chain bound](CHAIN.md), no two events in the same context have nested lists to either other context, as their probabilities sum to more than $8/45$.

For a pair in $A$, let $m,n$ be its common counts in $B,C$. Call it a double pair if both are at least two. The following facts will be used symmetrically for $A,B$.

1. The counts never vanish simultaneously. A double pair has $m=n=2$ and types from
   $$(34,43),\ (34,44),\ (35,43),\ (43,44),\ (44,44).$$
2. There is at most one event of type $53$ in $A$. It shares exactly one $C$ neighbor with every other event in $A$.
3. No event of $C$ has degree two towards $A$.
4. In the graph of double pairs, each event of type $34$ or $35$ has degree at most one. A $44$ with a $43$ neighbor has no further neighbors. Among $44$ events the induced maximum degree is two.

### Verification of the local facts

The [checker](wider.py) uses the [two-root matrices](MODEL.md) and [three- and four-root matrices](UNIFORM.md). As in [the earlier interval proof](UNIFORM.md#stability-for-unequal-weights), take ten times the real Gram matrix and bound the scaled mass $w$ of $k$ events in size $s$ by $200|sw-10k|\le10k$. For pairs also bound the unmarked cell on each side by subtracting the other masses from ten.

* Order the two types lexicographically. For each side let the common count run from zero to one below the smaller degree by the chain bound. The two private counts are obtained by subtraction. Of 232 profiles, 163 have strict integer contradictions. The remaining 69 satisfy facts 1 and 2.
* If $c$ sees only $x,y$ in $A$, then no other event of $C$ sees both, by the chain bound applied in $C$. Hence $n=1$. The common cell consists of $c$ alone and the state equation gives $(f_x+f_y,f_c)=p_c$, taking real products. Adding this equation excludes all 37 remaining profiles with $n=1$ under the degree-two assumption. This proves fact 3.
* Use the seven masks on each side for a center and two double neighbors, allowing either order of the surviving profiles. Test centers $34,35$, and centers $44$ with a $43$ neighbor. Also test all triples entirely of type $44$ except for the five intersection patterns listed in [the fan argument](UNIFORM.md). All 108 tested triples are excluded. The same 28 four-root tests as in that argument exclude a $44$ with three $44$ double neighbors. This proves fact 4.

Each of the 336 exclusions is checked with integer arithmetic including the residual allowance. An unexcluded profile is only a possibility in the count.

## Counting and the new type 53

Write $n_{de}(A)$ for the number of events of type $de$ in $A$, and $t_A=n_{53}(A)$. As before put $u=|E(A,B)|-30$, $v=|E(A,C)|-30$, $w=|E(B,C)|-30$. Then
$$
L_A=\sum_{\{i,j\}\subset A}(m_{ij}-1)(n_{ij}-1)
\le n_{34}(A)+n_{35}(A)+2n_{44}(A)\le v+n_{44}(A).
$$
Indeed only double pairs contribute positively, each with value one. Charge each meeting a $34$ or $35$ to that endpoint. Each remaining pair meets a $44$, which receives at most two charges by fact 4. Finally $v=n_{34}(A)+2n_{35}(A)+n_{44}(A)$.

Let $h_{bc}$ count common neighbors in $A$ and put
$$
S_A=\sum_{bc\notin E(B,C)} (h_{bc}-1)(h_{bc}-2)/2,
\qquad P_A=|\{c\in C:d_A(c)=5\}|.
$$
The [double count](NEAR31.md) now reads
$$
\begin{aligned}
\sum mn &= 10+3(u+v)+n_{44}(A)+w+S_A,\\
\sum m &= 30+3u+t_B,\qquad \sum n=24+3v+P_A,\\
L_A &= 1+w+n_{44}(A)+S_A-P_A-t_B.
\end{aligned}
$$
In the first line $(d-3)(e-3)$ is still the indicator of type $44$. In the second, degree five contributes one extra to $\binom d2-3d+6$. Every $c$ counted by $P_A$ contributes at least one to $S_A$, since its $h_{bc}$ sum to at least fifteen over at most seven nonedges.

Consequently $1+w\le v+t_B$ and $1+v\le w+t_A$. As $t_A,t_B\le1$, both must equal one and $S_A=P_A$. Take the two events $x\in A,y\in B$ of type $53$, and let $X=N_C(x)$, of size three. Every other $A$ event meets $X$ exactly once. If some $c\in X$ has degree five towards $A$, its $h_{bc}$ sum to at least $5+4\cdot3=17$ over at most seven nonedges. Since $(h-1)(h-2)/2\ge h-2$ at integer $h$, this contributes at least three to $S_A$, impossible. Thus no $c\in X$ is counted in $P_A$.

If $y$ sees $x$, the three $h_{yc}$ for $c\in X$ sum to $3+4=7$. Otherwise they sum to five, and at least one is zero since maximality forces $y$ to see some $c\in X$. Either way one of them is at least three. This gives slack outside $P_A$, contradicting equality.

Run the following with ordinary assertions from this directory.

```sh
python3 -B -S chain_bounds.py
python3 -B -S simplex.py
python3 -B -S wider.py
```

The optional command `python3 -B wider.py --generate` rebuilds [the data](wider.json.gz) with Clarabel, then checks each proposed exclusion before writing. There is no optimization claim about the interval.
