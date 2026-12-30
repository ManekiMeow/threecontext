# Six blockers force support at least five at repeated rays

**Proposition (computer-assisted).** Consider six contained bases in a
union of four disjoint covers in dimension ten. Suppose the minimum
transition support is four or more and no pairwise contacting
transversal hits all six. Then every ray occurring in at least two
of the six bases has **at least five contacts in each other cover**.

By the [two-basis theorem](../hit/hidden.md) no ray occurs four times.
The [three-basis test](../hit4/README.md) already gives the claimed
support bound at every triply used ray. We use this information in
the other direction by counting how many contacts a doubly used
ray can have with particular labels.

## Counting the masks

Suppose a doubly used ray $w$ sees just four coordinates in $A$. Call
its own cover $D$ and the remaining covers $B,C$. Call a ray of $A,B,C$
positive if it sees $w$. Its membership mask consists of its labels in the four
rows missing $w$, with bit values $1,2,4,8$. These are all its labels
since no positive ray can occur in either of the rows containing $w$.

By the [four-basis test](../fourfour/README.md) the four positive rays
in $A$ have masks $0,4,2,1$ in a suitable order. Equivalently the four
rows omit the coordinate sets `7,b,d,f` in hexadecimal. The masks
$14,13,11$, respectively missing bits $1,2,4$, must **all** occur
on positive rays in $B,C$ together. They are the three triples containing
bit 8.

Interchange $B,C$ and permute the first three bits as needed.

* If the three required masks can all be found on one side and none
  occurs on the other, choose $C$ for the side with all three. Test
  **0** allows none of them in $B$.
* Otherwise choose one representative for each of the three masks with
  representatives in both covers. This is possible even if some masks
  occur in both. Take the representatives of masks 14 and 13 in $C$
  and that of mask 11 in $B$. Test **1** thus requires 11 in $B$.

Write $M$ for the set of distinct nonempty masks on positive rays of $B$.
A chosen representative in $C$ has at least five contacts into $B$ and
therefore misses at most five of its rays. It misses every ray whose
membership intersects its own. Among nonempty masks only the singleton
complement of its triple can escape. Hence $|M|\le6$. In case of equality
$M$ contains all three masks $1,2,4$ in test 0 and both $1,2$ in test 1.

Test the maximal allowed sets, adjoining mask zero freely. Whenever a
five-element set lacks at most one required singleton, pad to six with
all required singletons present. Every smaller set is contained in some
five-element set. The permutations preserving these conditions give
74 tests in the first case and 279 in the second. The other cover
$C$ may use all masks from 0 to 14. We can
relax the requirement that the selected representatives occur once the
bound on $M$ has been deduced.

## Asymmetric Gram matrices

We use the [same test vectors](../fourfour/README.md), keeping $B,C$
separate. Positive types are grouped by mask $m$ and the set of
coordinates they see. For an allowed index $i$ let $K_i$ be the set
of slots missing its ray. An opposite mask can trigger the forbidden
contact test via this index, without sharing a membership with $m$,
only when it equals $K_i\setminus m$. If this opposite mask is
unavailable, enlarge the recorded support to contain $i$. This
allows several types to be combined and creates no false orthogonality.

* **R** uses the Gram matrix of the type sums and the four $q_i$
  directly. Require the expansions of $w$ in all eight bases tested
  against these vectors, the support restrictions and forced zeros.
* **J** adds the Gram matrices of the projected test vectors. Keep
  $q_i$ and a membership sum for each allowed mask in each of $B,C$.
  The Gram matrices projected onto all groups in each basis sum to the
  same unprojected matrix. Impose all orthogonal family inequalities
  from the four-basis test, using every threshold since the two covers
  differ. Finally take the Gram matrix of the projections of $q_i$ onto
  **different** groups as in test **C** of that proof. Use the full
  matrix with both sides explicit.

Thus the same integer residual criterion applies. Check the two archives
with `python3 -I check.py` in this directory using the standard library.
The optional [build.py](build.py) searches with NumPy, SciPy and SCS.
