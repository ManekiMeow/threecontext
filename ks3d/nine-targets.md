# The exact patterns at nine distance-seven targets

Keep the hypotheses and signs of [§50](tight-signs.md). Use angular
indices unless **slots** are specified as in [§51](no-seven-matching.md).
All three of the following restrictions are necessary.

**Lemma 52.1.** If $L=1$ the six positions outside $D$ have one
of three forms up to rotation and reflection. No form splits into
three pairs at distance three, or into two pairs at distance
three and one at distance six.

| slot starts of nonnegative pairs | angular positions outside $D$ | possible pairs at distance three |
|---|---|---|
| $0,2,9,1,8$ | $3,5,7,9,11,13$ | none |
| $0,2,9,6,3$ | $3,4,7,10,11,13$ | $4,7$ and $7,10$ and $10,13$ |
| $0,2,14,6,3$ | $3,6,7,10,13,14$ | $3,6$ and $7,10$ and $10,13$ |

Indeed $h=0$ and $|D|=9$ mean five nonnegative pairs with a
single duplicated endpoint. Traverse their starts as in §51.
Exactly one jump is 2. Start it at slot zero. If $k$ of the
other four jumps are $-3$, closure requires $30-10k\equiv0$
modulo 15. Thus $k=0$ or $3$. In the latter case reflection
leaves two possible places for the sole jump of 7. This gives
the table by reducing the slot endpoints $i,i+2$ to angular
positions $4i,4i+8$ modulo 15. After two disjoint pairs at distance
three the remaining pair is $3,11$ in the second row or $13,14$
or $7,14$ in the third.

**Lemma 52.2.** A pair of two extras with a full mark at outgoing
position $s$ can contribute two remaining targets only by its
opposite mate hitting **both** $s-2,s+1$. For an incoming mark
these targets are $s-1,s+2$.

Indeed §46 and §50 exclude both distance-six targets for the
marked ray itself, since $h=0$. The opposite mate loses $s-1$ in
§49, proving the assertion. In particular the two targets are at
distance three.

**Lemma 52.3.** Suppose an unmarked mate of a survivor in a triple
blocks three remaining targets and $L=2$. After rotation and
reflection the three are $13,14,1$ and the four remaining positions
outside $D$ are $0,6,7,8$.

Use the outgoing case at 0. As in §50 the only possible
nonnegative edges for three of the basis pairs form the path
$10,3,11,4$. If none of the five labels in §48 is missing, its
two internal vertices already use the full loss of two. If a
label is missing, no duplicated endpoint is affordable, so the
middle edge must be missing. In either case $10,3,11,4$ all
belong to $D$. The other two labels must give disjoint edges
avoiding those positions. For residues 0 and 2, the edge $0,7$
is impossible since 7 projects opposite 0 and 0 has a different
perpendicular mate. The option $10,2$ repeats 10. Thus $5,12$
is forced. For residues 2 and 4 the options $12,4$ and $7,14$
are excluded by the existing targets (14 is blocked by the mate
at 0 and outside $D$). This forces $2,9$ and proves the list.
