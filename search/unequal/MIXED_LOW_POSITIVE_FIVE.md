# A uniform positive tail from a ten

In a GHZ realization take any positive ten $C$, any target $A$ of
size $a$ and any third context $B$. For $i\in C$ keep the two
largest positive entries $\operatorname{Re}(f_i^* f_j)$ toward $A$,
or all such entries if fewer. Write $e_i$ for the sum of all other
positive entries in that row. Here the $f_i$ are the usual
state-weighted events. In any dimension over either field,
$$
\boxed{\sum_{i\in D} e_i>1/150000\quad
       \text{for every five rows }D\subset C.}
$$
In particular at least six rows have three or more entries strictly
above $\tau=1/(750000(a-2))$, and at least **26 entries** are above
$\tau$ in total. Between two tens this threshold is $1/6000000$.
This strengthens the [five-row theorem](FIVEANY.md), since other
entries can be negative, tiny or purely imaginary.

## Five rows with small omitted mass

Assume $\sum_{i\in D}e_i\le E=1/150000$. Write $Q=2209/23425$.
A row with two chosen entries satisfies
$$
p_i\le Q + (38116/23425)e_i.
$$
Indeed their sum $u$ is at least $p_i-e_i$. In the
[positive simplex argument](MIXED_LOW_POSITIVE.md#positive-low-degrees)
the coefficient on $p_i$ is $23425/2209$, that on $u-p_i$ is
$38116/2209$, and all the remaining costs are nonnegative.
Rows with one positive entry satisfy the stronger cap $1/25$.
Since the five probabilities total at least $4/9$, and
$1/25+4Q+2E<4/9$, each row has a selected pair.

Draw the five pairs as edges on $A$. Every $k$ of them occupy
at least $k+1$ vertices for $2\le k\le5$. Otherwise enlarge the
occupied set to $k$ and take $S$ to be the $k$ rows and $T$ the
remaining columns in [quantitative expansion](MIXED_LOW_POSITIVE.md).
The positive mass on $S\times T$ is at most $E<1/10000$.
This excludes repeated edges and cycles.

We give two short Gram tests below forcing any three edges forming
a path or a star to have total row mass below $255/1000$. Since
$255/1000+2Q+2E<4/9$, all components have at most two edges.
Thus their sizes are $11111,2111,221$.

## Allowing small and negative overlaps in the tests

Use [the checker](mixed_low_positive_five.py) with
[these integer data](mixed_low_positive_five.json.gz).
Each of the 77 tests has a real Gram matrix of vectors of norm at
most one, so each scalar coordinate has modulus at most one.
On a selected row $i$ and the displayed column set $L$, containing
both its chosen columns, write $t_{ij}=\operatorname{Re} f_i^* f_j$.
Use the following expressions as nominally nonnegative.
$$
\sum_{j\in L}t_{ij}-p_i,\qquad
-t_{ij}\quad(j\in L\text{ outside the chosen pair}).
$$
Their **total negative part** is at most $e_i$. For the first
expression use the state equation, which bounds its negative part
by positive mass outside $L$. The remaining expressions charge
disjoint omitted entries inside $L$.

All other inequalities are exact. With nonnegative multipliers of
maximum $b$, the combined expression including equations and
factored PSD terms is at least $-bE$. For the resulting linear
form $c+\sum_j r_j x_j$ the integer checker verifies
$$
150000\left(c+\sum_j|r_j|\right)+b<0,
$$
a contradiction. Run `python3 -B -S mixed_low_positive_five.py`
and the [four preceding tests](mixed_low_positive.py).
For optional regeneration use `--generate` without `-S`.

## The triple and forest matrices

* For a marked three-edge path or star, use the
  [small-neighborhood Gram](ROWCAPS.md) with masks $3,5,10$
  or $3,5,9$. The marked rows retain individual products against
  **all** displayed columns. Use the nominal rows above. Their
  products with $B$ mask groups vanish only when intersection
  with a chosen pair requires it. Other groups in $C$ and all
  groups in $B$ use actual contact masks, so the state sums at
  the columns remain exact. Assume the three marked rows have
  total mass at least $255/1000$.
* For the three forests use the projection matrices, maximum rows
  $w,v$ and residual variance inequality of [the five-row
  argument](FIVEANY.md#gram-conditions). Again the five marked
  rows retain free direct products against all displayed columns,
  and use the nominal rows. Keep the third-projection zeros on
  their chosen pairs. **No** two rows are assumed to have
  orthogonal projections onto $A$, since unchosen contacts can
  be shared.

Use the same [cases for $w$](FIVEANY.md#covering-all-contact-patterns)
on **actual contacts**, including whole-pair cases with flexible
other contacts. The same two masks require the row $v$.
The first path can still be reversed, so the six codes on its
columns are $0,1,2,3,5,7$. Beyond it leave all contacts of $v$
flexible except in the following instances.

* For $221$ with first code zero, fix the second path up to
  reversal, with the same six codes. The row $w$ misses that path.
* For $2111$ with first code zero, fix the two bits on the first
  isolated edge in all four ways.
* For $2111$ with first code two or five, the three isolated edges
  can be permuted. Their first endpoints are the contacts of $w$.
  If $v$ sees a second endpoint, move that edge first and fix code
  two or three there. Otherwise its codes are zeros and ones.
  Put the ones first and use all four possible counts.

## Counting entries above the threshold

A row with at most two entries above $\tau$ has $e_i\le(a-2)\tau$
when it has two positive entries, and $e_i=0$ otherwise. Thus at
most four rows have this property. Each costs $1-9p_i>.15$ by the
probability bounds above.

If only one entry is above $\tau$, its value $z$ is at least
$x-E$ for $x=p_i$. In the notation of the
[singleton proof](MIXED_LOW_POSITIVE.md#positive-low-degrees)
this gives $x\le1/25+4E$. To verify it, assume $x>1/25$.
When $t=x$ we have $z=y\le x(1-x)/(1+3x)$, so
$4x^2\le E(1+3x)\le 4E/3$, impossible. Otherwise the discriminant
in $y$ before replacing $z$ gives
$$
4z^2(1+3t)\le x(1-t)(t-x+4z).
$$
The left minus right is increasing for $z\ge x/2$. Substitute
$x-E$ and discard the positive square in $E$ to obtain
$(1+15t)x\le t(1-t)+(4+28t)E$, proving the claim.

Thus a row with one retained entry costs more than $.63$.
A row with none has $p_i\le a\tau\le E$ and costs more than
$.99$. The deficit budget is one. A zero leaves nine rows with
at least three entries. A singleton leaves at most two doubletons,
giving $1+2\cdot2+7\cdot3=26$. Otherwise four doubletons and
six rows with at least three entries also give 26.
