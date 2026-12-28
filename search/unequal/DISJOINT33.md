# Packing complete three-by-three blocks in two tens

Use the hypotheses and notation of the [heavier-triple
bound](THREE_BY_THREE.md), including the third context of size eleven.
A block $X\times Y$ consists of three events of each ten with all nine
contacts present. Two blocks are disjoint if their row triples are
disjoint and their column triples are disjoint.

## A deficit charge

Each block has
$$
p(X)+p(Y)<7/12,\qquad
\sum_{i\in X\cup Y}(1-9p_i)>3/4.
$$
Orient the block so $p(X)\ge p(Y)$ and take the 13 remaining profiles
in the heavier-triple bound. Append the negated inequality
$12(p(X)+p(Y))\ge7$ to the same Gram test. All 13 cases contradict
positive semidefiniteness by [integer certificates](k33budget.json.gz)
checked by [k33budget.py](k33budget.py).

Thus there are **at most two pairwise disjoint blocks**, since the two
tens have total deficit two. If there are two, the eight remaining
events in the tens have total deficit less than $1/2$. Consequently
all eight have probability above $1/18$ and none is a singleton in
either direction. At most three can have degree two on either side
by the [simplex inequality](SIMPLEX.md).

## The cross contacts between two disjoint blocks

For blocks $X\times Y$ and $U\times W$ label the four triples so that
$X$ has maximum mass among them. This is possible by transposing the
tens and exchanging the two blocks. Then

* The three rows in $X$ have mutually disjoint sets of neighbours
  outside $Y$, of sizes $(2,2,1)$ or $(2,2,2)$.
* The contacts $X\times W$ form a matching of size two or three.
* The contacts $U\times Y$ also contain a matching of size at least two.
  At least one of the two cross patterns is a perfect matching with no
  further contacts.

Here is the complete list left by the tests. In the first two columns
list the counts of masks on $X$ for all ten columns and for the three
columns of $W$, respectively. In the last column list the three masks
on $U$ of the columns in $Y$, sorted up to permutations of the bits.

| All ten | In $W$ | Mask triples for $Y$ |
| --- | --- | --- |
| 22201003 | 01101000 | 124 |
| 12202003 | 01101000 | 012, 016, 112, 124, 125 |
| 12202003 | 10101000 | 124 |

For example, 016 means one column sees no row of $U$, another the first
row and another the second and third rows. These are necessary patterns
only.

### Two stages of the check

Start with the 13 possible profiles at $X$. Choose how many columns of
each mask are in $W$, requiring sum three, no member of $Y$, and no
row of $X$ meeting all of $W$. The last condition follows from the
[three-by-four exclusion](THREE_BY_FOUR.md). Sort up to permutations
of $X$ preserving the profile. This gives 130 cases.

For each of 127 cases outside the displayed table keep the three
individual rows in $X$ and the group $U$. Group columns by their
exact mask in $X$ and membership in $W$. Contacts with $U$ are complete
on $W$ and unrestricted elsewhere.

For each of the three remaining cases split $U$ and $Y$ into individual
events. The contact pattern of $U\times Y$ has no full row or column
by the same three-by-four exclusion. Up to independent permutations
of $U,Y$ there are 17 possibilities, since the columns were identical
in the first test and $U$ was a single group. Impose those contacts and
noncontacts. Keep the remaining contacts to $U$ outside $Y,W$
unrestricted. This excludes 44 of 51 cases.

### Gram conditions

Use the [projected Gram system](THREE_BY_FOUR.md) on displayed row
and column groups, in the order $f,P,T$ of the [forest
proof](FIVEANY.md), with unscaled state. Thus $P$ projects to the third
context and $T$ to the other ten. At an unrestricted row-column pair
both the overlap and the product of the two $P$ projections are free.
Each column list sums to $\psi$, so pair those three identities with
every displayed vector.

At a group of size $m$ impose $9p\le m$ with $p$ the group mass. For a
singleton use $(P,T)=0$. For a nonsingleton group or any of
$X,X\cup U,Y,W,Y\cup W$ impose
$$
8(P,T)\le (m-1)p,\qquad 8(P,T)\le (7+m)p-(m-1).
$$
Here the vectors denote sums over the set. These are the reflected-vector
bounds on the set and its complement in the ten. Repetition of the same
bound is harmless. Finally $p(X)$ dominates all three other triple masses,
and both $X\cup U$ and $Y\cup W$ have mass at least $5/9$ by the cap on
the other four events of the corresponding ten.

[disjoint33.py](disjoint33.py) checks [171 integer
certificates](disjoint33.json.gz) by the [residual rule](ROWCAPS.md),
using the bound one on all Gram entries. Run both scripts with
`python3 -B -S` for verification.
