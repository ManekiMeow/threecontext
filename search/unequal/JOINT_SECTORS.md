# A sparse basis for the joint test with one to four sixes

[Generator](joint_sectors.py) · [Controls](control_sectors.py) · [Ray projection check](control_hub_projection.py) · [List test](SIX_PROFILES.md#joint-test-on-the-reduced-tables)

The model `--sectors` covers the same 3,602 ordered profiles and
every possible direction of the one to four sixes. As for `--lists`,
the hypotheses are a positive $(10,10,11)$ realization over either
field and a maximal triangle-free extension with all directed degrees
at least three. There is no dimension restriction. Only the three
matrix families discussed below change. The changes of basis themselves
hold for arbitrary sizes, without maximality or degree restrictions.

Use real Gram entries, taking real parts **after** complex orthogonal
projection. The slot numbers below start at zero. Each change of basis
first takes integer combinations of the actual vectors in an individual
sample. Whenever two groups of columns are orthogonal, set their mutual
entries to zero in the Gram and impose those entries separately as
scalar equations. Keep the entries involving any unsplit column in the
same matrix. This last point matters because testing each group with
the unsplit columns separately could lose a constraint on their joint
contribution.

## A missing pair

Use the [endpoint matrix](JOINT_ENDPOINT.md) with the two degree
flags for at least four. The rays of the missing endpoints $i,v$ are
orthogonal. In the ten witness slots write $L_j$ for slot $j$,
summed over the witnesses of the indicated label. Slots $6,8$
are on $i$ and $7,9$ on $v$. Subtract the projection onto both
rays from each of the first six slots. In order, subtract
$$
 L_6+L_7,\quad L_8+L_9,\quad L_6,\quad L_7,\quad L_8,\quad L_9 .
$$
Each neighbor sum includes its own endpoint, and the other endpoint
is orthogonal to the entire list by triangle freedom. The same
orthogonality holds for projections of the witness into the two
contexts. For an endpoint tag keep the endpoint vector and subtract
it from the tagged state. Leave this difference unsplit since it
can have a component along the other ray.

## A signed matching

Keep the [level-two matching matrix](JOINT_SELECTED.md) on the same
two flags. For a fixed matching, let $V$ be the set of its endpoints
in the target $B$. Separate the span of $V$, that of $B\setminus V$,
and the orthogonal complement of the full target. With the notation
$L_j$ for summed slots, the three lists are respectively
$$
 (L_5,L_6,L_7),\qquad
 (L_2-L_5,L_4-L_6,L_0-L_7),\qquad (L_1-L_4).
$$
Indeed $P_B f_x$ is supported on the neighbors of $x$ in $B$ and
$\psi$ is the sum of all the events in $B$. Multiplying all slots
by the signed matching label preserves the identities. Keep $L_3$,
the sum over the other source list, unsplit.

## A center and its neighbors

Use the [compact center matrix](JOINT_HUB.md#smaller-test-for-the-degree-two-solve).
Fix $x$ in $A$, and write $R=P_x$ for the orthogonal projection onto its ray.
All formulas below hold on weighted event vectors before taking real products
or averaging. Slots are numbered from zero in the order of JOINT_HUB.md.

For center label $d$ the four vectors have projections equal to the second
vector (slot 1). In fact $R\psi=f_x$ and $R S_D(x)=f_x$, since $x$ has
zero overlap with every member of $D$ outside its list.

For a group of local neighbors $y$ in $D$ put $E$ equal to the remaining
context. Let $L_j$ denote the six summed columns, with the flags for the
degrees into $A,E$ fixed. Their projections, in order, are
$$
(L_4,L_5,L_4,0,L_4,L_5).
$$
Each $S_A(y)$ contains $f_x$ and otherwise contains vectors orthogonal to it.
Each $S_E(y)$ is orthogonal to $x$ by triangle freedom. Slot 5 already
contains the projections of slot 1.

For whole-class columns $W_j$ first fix the same two flags, and then sum
over the flag for the degree into $E$. Use the same sum for corresponding
local columns. The projections of whole-class columns are
$$
(W_4,L_5,L_4,R W_3,W_4).
$$
Indeed, the nonneighbors contribute nothing to $R W_1$ or $R W_2$.
Leave $W_3$ as it stands. It can couple to both groups.

Use the compact labels. Keep every vector wholly supported on $x$, and
replace each other vector except the whole-class slot 3 by its difference
from the displayed projection. This is invertible on the original compact
columns evaluated at a physical example. To see the only apparent gap,
for the low incoming whole class, $W_2$ needs the sum of local slot 4 over
low incoming labels. One such local column was dropped during compression.
For side $D$, the required sum is
$$
\sum_d d_D f_x\mathbf1_{d(x)=d}
\; - \sum_{\text{high incoming local classes}} L_4.
$$
This is available from the center and retained columns. In a raw table the
simpler direct sum of low incoming $L_4$ agrees against every other column
by the hub relations, including the omitted column itself.

## Splitting equal roles

Whenever the two endpoint contexts, the two matching sources or
the two sides of the center have equal size, the average over
physical orders includes the exchanged order with the same weight.
It induces an involution on the column labels.

* Exchange endpoint tags, reverse witness degrees and exchange the
  pairs of slots $(2,3),(4,5),(6,7),(8,9)$ in each witness label.
* Exchange the two matching sources. A change of orientation of any
  matching pair only gives a common sign to its columns.
* Exchange both pairs of center sides (neighbor and whole-class),
  reverse center degrees and interchange center slots 2 and 3.
  The partner degrees are always listed with the center context first.

Use sums and differences of exchanged columns, keeping every fixed
column with the sums. The mixed products vanish on averaging because
they change sign. Impose these zeros explicitly as well. If the
exchange combines the two orthogonal endpoint rays, treat their
direct sum as one subspace. This does not assume a symmetry of the
example.

## Verification

Run the following from this directory.

```sh
python3 -B -S control_sectors.py
python3 -B -S control_hub_projection.py
python3 -B -S joint_six.py --sectors
```

The first control uses H33 and its two labelled refinements. It
compares ranks by exact elimination, tests positivity of the 21
input and 27 output matrices and checks 6,078 zero entries. A formal
complex example of sizes $(10,10,11)$ checks a further 3,571 zeros
for the endpoint and center families. Its Hermitian form is
indefinite. The second control reconstructs the largest change of
basis directly at 302 individual centers, including the same formal
example. The underlying moment tables have separate controls in the
three linked notes.

For numerical proposals use fresh output names. The proposal and
integer replay must use the same choice of basis.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B joint_high_solve.py \
    --sectors --threads 3 --sdp-seconds 12700 --save sectors.npz --out sectors.json.gz
python3 -B joint_trial.py sectors sectors.npz
```

If a certificate is produced, check it with
`python3 -B -S joint_six.py --sectors --file sectors.json.gz --compare`.

## First full attempt

The original basis reached the memory guard before the first
iteration. With the new basis the coefficient matrix of the
factorization had 10,001,245 nonzeros, down from 33,255,260.
The new run reached iteration 26 with about 13.3 GiB resident.
It was interrupted during a workspace transition before saving a
proposal. Its last reported primal residual was $3.23\,10^{-5}$.
No certificate or conclusion about feasibility resulted. The next
[test with a unique six](JOINT_ONE.md) uses the same basis on a
smaller class and adds the reciprocal labels.
