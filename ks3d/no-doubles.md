# No double class in the repeated order

**Theorem 54.1.** In [§53](no-repeated-29.md), through order
30, the repeated order with projection classes of size at most
three has no double class.

## Splitting one triple

By §53 a double class requires $t=4,d=1,z=0$. In the step-four
slot order of [§51](no-seven-matching.md) there are four blocks
of three slots, a double and a singleton. These last two must
be adjacent. Indeed the six block ends must contain **all five**
residues modulo five, as every neighbouring basis pair has a
nonpositive distance-four product. If the shorter separation
between singleton and double contains one or two triples, rotate
and reflect to put the end immediately before the singleton at
slot 0. The block ends would be $0,1,4,6,9,12$ or $0,1,4,7,9,12$,
both missing residue 3.

Thus we can use five groups $L_i,M_i,R_i$ in slots $3i,3i+1,3i+2$,
where the singleton $L_0$ precedes the double $M_0,R_0$.
Use these symbols also for heights. The nonzero angular excesses
$a_j$ are at $0,2,5,8,11,14$. The only two ends of equal residue
are 0 and 5, so only one of these two spacings can have a positive
inner product. In fact it has to be 5. Indeed

$$
\prod_i R_i L_{i+1}=\prod_i L_i R_{i+1}
 = \prod_i F_{3i}>\prod_i\sin a_{3i+2}.
$$

Here $F_{3i}$ is the sine of the sum of five successive gaps
starting at $3i$. It is at least $\sin a_{3i+2}$, strictly so at
$i=0$. Thus some boundary $R_i,L_{i+1}$ has positive inner
product. This fixes the sole full or split mark at $R_1,L_2$.

## Three selections

Each of the five bases has one member of each type. Each type
alone is independent. Its positions have angular index distances
three and six. Three is too short for a contact, and §46 excludes
all direct distance-six contacts since $z=0$.

Put $x=0$. Try all five middle members, selecting the pole along
the middle projection in each of the five frames. This works
also at the double since its two projections are perpendicular.
Every active pair with a survivor is already met. Thus some
middle line must have a pair of two extras. The budget is four
extras. By §50 a lower replacement on the marked spacing requires
a pair of two extras on the outer line of class 1 or 2. This
exhausts the budget and excludes splitting the mark. Its lower
member contacts the original at the other end.

Now select the five **outer** poles, meaning the ones along
$L_i,R_i$ in each triple and along $R_0$ in the double. This
disables all middle alternatives. There is no pole at the
singleton. Select all five members of the same type as the lower
replacement, and that replacement too. This hits every obligation,
including any required opposite pairs of survivors.

To see independence, the sign calculation in [§37](outer-tests.md)
still applies at the four boundaries with nonpositive product.
The other two aligned distance-four entries are strictly positive
by Lemma 32.1, even if one is at the split. Thus among the
distance-six pairs of the $R$ type only $R_1,R_3$ can have
nonnegative inner product, and among the $L$ type only $L_0,L_2$.
Lowering a height can create a contact only at such a pair.

* A lower replacement at $R_1$ already contacts $L_2$ and so
  cannot contact its basis mate $R_3$.
* A lower replacement at $L_2$ already contacts $R_1$ and so
  cannot contact its basis mate $L_0$.

This gives the required contradiction. The remaining repeated
orders have only triples and singletons.
