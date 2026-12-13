# A count by the residues of the middle members

Keep [§72](one-fewer-charge.md). We now have $z=t-3$, $Q=2p$
and exactly one positive opposite triple. Translate its **slots**
to $0,1,2$. Call a marked direction *saved* if the marked ray
has a survivor mate or a marked mate, so it needs no unmarked
extra as mate. Write $c$ for the number of saved directions.
They all belong to this one triple.

**Theorem 73.1.** At least one direction is saved.

## A residue identity

Index every basis by its slot residue modulo five. Write $b_r$
for the number of triples starting in residue $r$ and $z_r$
for the indicator that all three short products starting in
residue $r$ are positive. Let $q_r$ count charged spacings
starting in residue $r$. The zero angular gaps of a triple
occur at its first two slots, so
$$
 q_r=2-b_r-b_{r-1}+z_r .
$$

**Lemma 73.2.** Give every charged spacing at $k$ one place
in each residue $k-1,k+2$. Also give each neighbouring pair
counted in $z$ one place in each of its two residues. Then
the number of places in residue $r$ is exactly
$$
 q_{r+1}+q_{r-2}+z_r+z_{r-1}
 =4-t+b_{r-1}+z-z_{r+2}=1+b_{r-1}-z_{r+2}.
$$
This counts the middle occurrences in that basis, with just
one correction for $z$.

Suppose $c=0$. Since $Q=2p$ no charge can split and every
extra is in a pair with one full mark. The two places per
charge bound all the targets of that pair outside $D$.
Indeed at slot $k$ an outgoing mark and its mate have targets
$k-6,k+4,k+7$. At $k+1$ the incoming list is $k+7,k-3,k-6$.
These give the same two residues and the pair can use each
at most once. A direct distance-six contact uses the places
allowed for its neighbouring pair.

Each basis needs at least one such place. The two outer
residues 0 and 2 of the positive class each need at least
two, since that class removes one of the two non-neighbouring
basis pairs from $D$. Thus
$$
 b_{r-1}\ \ge\ \mathbf1_{\{0,2\}}(r)+z_{r+2}.
$$

## Placement of the triples

In particular there must be starts in residues 4 and 1.
Avoiding the triple at 0, these are respectively $4$ or $9$
and $6$ or $11$. Disjointness leaves $4,11$ or $6,9$.

* With three triples at $0,6,9$ the gaps at 3 and 13 are
  between singletons, requiring two contacts with the same
  basis label. With starts $0,4,11$ the gaps at 6 and 10
  are the only ones in their respective residues. Both must
  be nonpositive since $z=0$. This contradicts [Lemma 61.1](four-triple-cuts.md)
  with the triple at 0.
* Adding a fourth triple to $0,4,11$ leaves start 7 or 8.
  By reflection take 7. Now $z=1$, and the displayed inequality
  restricts its one residue to 3 or 0, from the remaining
  starts 0 and 7. But the positive angular gaps are at
  $2,3,6,9,10,13,14$. The unique starts at 2 and 6 must
  both be nonpositive, contradicting Lemma 61.1 with the
  triple at 11.
* Adding a fourth triple to $0,6,9$ leaves start 3 or 12.
  Either way there are four consecutive triples and three
  consecutive singletons.

## The last placement

No two triples in the last placement are separated by one
singleton. Thus no full lower ray can hit a target outside
$D$ by §68. All targets left after $D$ and the direct distance-six
contacts must be hit by the mates of full marks. There are at
least $15-8-2=5$ such targets for three pairs. Assign each
target to one pair. At least two pairs get both targets.

For each such pair use [Lemma 60.2](second-mate.md). Its proof
still holds. The switched lower member is in a pair of two
extras, the other selected extras point as occurrences, and
any higher member is the mate of a full lower mark. At a
positive triple such a mate might itself be lower, in which
case it is harmless in the switch by the strict inequalities
of §60. The only possible blockers of a remaining target are
still the listed mates. Thus each doubly assigned pair requires
an unused entry of another pair's two-target list. The two
entries are distinct, but at most one is unused. This proves
the theorem.
