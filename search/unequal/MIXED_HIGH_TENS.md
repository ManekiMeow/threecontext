# Four units of excess in a ten facing another ten

**Theorem.** Consider any positive three-context GHZ realization with
two tens $A,T$. Write $B$ for the remaining context, of **arbitrary**
size. Let $m_x$ be the smaller of the two numbers of missed events
from $x\in A$ into $B,T$. Then
$$
\boxed{\sum_{x\in A}(5-m_x)_+\le4.}
$$
This holds in every dimension over either field and in every
triangle-free extension. At $(10,10,11)$ the summand equals
$\max(0,d_T(x)-5,d_B(x)-6)$. Thus at most four rows of each ten
can have degree at least six to the other ten or at least seven
to the eleven, combined. If one misses only three on one side,
at most two other rows may miss only four on either side.

## Mass inequalities between tens

The proof needs the following strict bounds. For rows of $A$ the
degrees in this table refer to $T$ alone. The units are thousandths.

| Degree | $1000p_x$ below | Two degrees | $1000(p_x+p_y)$ below |
| ---: | ---: | ---: | ---: |
| 6 | 91 | 6 and 6 | 177 |
| 7 | 68 | 7 and 6 | 151 |
| 8 | 38 | 7 and 7 | 128 |

Apply [the group projection Gram and trace inequalities](PAIR_FIVE.md)
with the relevant rows as marks. On the third side $B$ leave all
group sizes unspecified.

* For one row of degree $d$ the source sizes are $(1,9)$ and the
  sizes in $T$ are $(10-d,d)$.
* For two rows of degrees $d,e$ the source sizes are $(1,1,8)$.
  With $j$ common neighbours in $T$ the sizes in mask order are
  $(10-d-e+j,d-j,e-j,j)$. Use every $d+e-10\le j\le5$,
  exhaustive by [the common-list theorem](COMMON.md).

Assuming the negations of the bounds gives three single-row and
nine two-row [integer contradictions](mixed_high_tens.json.gz).
The [checker](mixed_high_tens.py) combines equality multipliers,
nonnegative weights on inequalities and factored PSD contributions.
The constant plus ten times the sum of absolute nonconstant
coefficients is strictly negative. Every variable is bounded by
ten in absolute value. The Gram vectors have norm at most one
and the trace terms use only groups with known size at most ten.
Run **python3 -B -S mixed_high_tens.py**. Optional regeneration
uses **python3 -B mixed_high_tens.py --generate**.

## Adding the two directions

Write $w_x=(5-m_x)_+$. No event misses fewer than two on either
side by [the consecutive-singleton theorem](NO_CONSECUTIVE.md).
For positive weight choose a side attaining the minimum number
missed and label the row by that side. The bounds above and
[the two-step bounds](MIXED_HIGH.md) give the following strict
upper bounds in thousandths.

| Weight | Label $T$ | Label $B$ |
| ---: | ---: | ---: |
| 1 | 91 | 88 |
| 2 | 68 | 62.5 |
| 3 | 38 | 29.5 |

Take a minimal collection of rows of total weight at least five.
If its cardinality is $r$, its mass in thousandths must be at least
$1000(r-1)/9$ by the cap on the other rows in $A$.

* A weight three with a second row of weight at least two costs
  below $38+68=106$, impossible for a pair. With two rows of weight
  one it costs below $38+2\cdot91=220$, impossible for a triple.
* Two rows of weight two and one more row cost below $128+91=219$
  if both twos are labelled $T$, and below $62.5+68+91=221.5$
  otherwise. Both contradict the triple minimum. This also covers
  three twos.
* One two and three ones require at least $1000/3$. If the two
  is labelled $T$ and at least one of the ones is also labelled
  $T$, their combined cost with the others is below
  $151+2\cdot91=333$. Otherwise a two labelled $T$ gives below
  $68+3\cdot88=332$. For a two labelled $B$, if at least one
  of the ones is labelled $B$ the bound is
  $62.5+88+2\cdot91=332.5$. With all three ones labelled $T$
  use $62.5+177+91=330.5$.
* For five ones, if at most one is labelled $T$, the bound is
  $91+4\cdot88=443$. Otherwise sum the pair bound 177 over all
  unordered pairs of rows labelled $T$. Their average is below
  $88.5$, so the total of all five is below $442.5$. Both
  bounds are below $4000/9$.

This excludes every collection of weight at least five.
