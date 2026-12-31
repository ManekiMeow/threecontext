# A six starting in the eleven is the only six

[Generator and checker](six_meet.py) · [Integer certificates](six_meet.json.gz) · [Independent reconstruction](audit_meet.py)

**Theorem.** Suppose a positive $(10,10,11)$ realization over either
field in any dimension has a maximal triangle-free extension with all
directed degrees at least three. If an event of the eleven sees six
members of a ten, every other directed degree is at most five.

The earlier [uniqueness result](SIX_INTO_TENS.md) rules out any
second six pointing into either ten. We exclude a second six pointing
into the eleven. Thus the [single-six joint test](JOINT_ONE.md)
covers the entire case of a six starting in the eleven.

## Fixing the first six

Let $A$ be the eleven, $T,B$ the tens, and $x\in A$ with six
neighbors $W$ in $B$. Use the [companion theorem](SIX_COMPANION.md)
and write $Y=\{y_1,y_2,y_3\}=N_T(x)$, $R=T\setminus Y$ and
$U=B\setminus W=\{b_1,b_2,b_3,b_*\}$. There is one companion
$c\in A$ with all three neighbors in $Y$. The remaining nine
members of $A$ form pairs $D_i$ and a triple $E$. Use
$$
 N_A(y_i)=\{x,c\}\cup D_i,\qquad N_B(y_i)=U\setminus\{b_i\},
 \qquad N_A(b_*)=E.
$$
The lists in $A$ at $b_i$ are $D_i$ and one or two members of
$E$ together. Also $N_B(c)\subset W$ and $N_T(b_*)=Y\cup J$
with $J\subseteq R$. By the [common position bound](SEVEN_LABELS.md),
$|J|\le1$. Members of $J$ miss $x,c,E$, using the disjointness
of $J$ and $N_T(c)\setminus Y$ for the absence of $c$.

## Locating a second six

Suppose $s$ sees six in $A$. It has exactly three neighbors in
the opposite ten by the [partition proof](SIX_ROLES.md). Record
the indicator $q$ of $c\in N_A(s)$, the three counts
$d_i=|D_i\cap N_A(s)|$ and $e=|E\cap N_A(s)|$.

* If $s\in T$, then $s\in R$ since each $y_i$ sees just four
  in $A$. It misses $x$. Its triple in $B$ contains **at most
  one member of $U$**. In fact the $A$-lists of any two members
  of $U$ cover at least five positions other than $x$, but $s$
  misses only five positions in all. If $s$ sees $b_*$, then
  $e=q=0$. Otherwise $e\ge1$ since the missing pair $s,b_*$
  needs a witness in $E$. If $s$ sees $b_i$, then $d_i=0$
  and $e\le2$. At $e=2$ the third member of $E$ must see $b_i$.
* If $s\in B$, then $s\in W$ since each member of $U$ sees at
  most four in $A$. Thus $s$ sees $x$ and its triple $Z=N_T(s)$
  lies in $R$. By the [rim argument](SIX_RIM.md#bounds-from-the-other-sides),
  $e\le2$.

Use $d_i=0,1,2$ and $q\in\{0,1\}$ with
$e=6-q-\sum_i d_i-[s\in W]$. Sort the three $d_i$, or only the
last two after naming a marked $b_i$ as $b_1$.

| Location of $s$ | Triple | Initial cases | Certificates |
| --- | --- | ---: | ---: |
| $R$ | Three in $W$ | 11 | 11 |
| $R$ | $b_1$ and two in $W$ | 3 | 3 |
| $R$ | $b_*$ and two in $W$ | 1 | 1 |
| $W$ | Three in $R$ | 11 | 13 |

In all cases split $D_i,E$ by contact with $s$, omitting empty
groups. Keep $x,c$, the three $y_i$, the four members of $U$ and
$s$ individually. Outside these groups split the opposite ten by
membership in the triple. Use the specified contacts and absences at
$x,Y,U$, the two full lists at $s$ and the forbidden rectangle
between its lists. Unspecified contacts stay free. In particular,
a possible common neighbor **in $A$** of two members of $B$ does
not forbid a common neighbor **in $T$**.

## Two refinements in W

For $q=0$, $(d_1,d_2,d_3)=(1,1,2)$ and $e=1$, forbid contacts
between $Z$ and $b_*$. Indeed such a contact would place its
endpoint in $J$, missing $x,c,E$. It must also miss the four
members of the $D_i$ seen by $s$. This leaves at most two available
neighbors in $A$.

For $q=1$, $(d_1,d_2,d_3)=(1,1,1)$ and $e=1$, use three tests.
Either $J$ is empty or its one member lies in $Z$ or in
$R\setminus Z$. Specify the exact list of $b_*$ in $T$ and
separate the member of $J$ if present. It misses $c,E$. If it
lies in $Z$, it must see the three members of the $D_i$ missed
by $s$, since these are the only three available neighbors in
$A$. Consequently it misses all three $b_i$.

## Verification

Use the [grouped projection inequalities](SEVEN_SHADOW.md#verification)
with residual coordinate bound ten. Average over permutations of
the three indices preserving the counts $d_i$ and any marked
$b_i$. These are relabelings of the conditions, without any symmetry
assumption on the physical events.

```sh
python3 -B -S six_meet.py
python3 -B -S audit_meet.py
```

The second check starts with individual six-element subsets of the
eleven and possible contacts in $U$. It recovers 489 labelled
choices before relabeling and 26 initial groups of cases. It
constructs the constraints from individual contacts and compares
two expansions of every certificate. Optional numerical regeneration
uses `python3 -B six_meet.py --generate`.
The replay checked 596,277 ordered column pairs. All 28 integer
upper bounds are negative, with largest $-356028699363991534$.
