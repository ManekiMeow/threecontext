# Minimize the family of bases as well as the ray set

Start with a smallest hypothetical real KS set $S$ of size at most 30.
Choose an inclusion-minimal family $\mathcal B$ of its bases which no independent
set meets. **All orthogonal pairs still forbid simultaneous selection**, including
those outside $\mathcal B$. Only the obligation to hit a basis can be removed.
Every ray occurs in $\mathcal B$, or deleting an unused ray preserves the contradiction.
Minimality in this note always concerns the family of obligations. It is not
automatic from deleting rays.

Write $b=|\mathcal B|$, $m_x=|\{T\in\mathcal B:x\in T\}|$, and count $h_x$ using
only $\mathcal B$. We call its bases avoiding $N(x)$ the survivors at $x$.

## What survives this reduction

**Lemma 19.1.** The conclusions of [§17](four-basis-minimum.md) and
[§18](frame.md) hold for the required bases, treating an omitted basis like
an absent frame. In particular $h_x\ge5$ through order 30.

*Proof.* The sign test in §18 chooses no coordinate axes, so works whenever
the frame is omitted. The same applies to the closed quadrant in §12, which
leaves the two boundary poles and $x$ at zero. Thus at $h_x=4$ the three
mandatory pole pairs really do give **required** bases.

For clarity, these are the details needed to use Sections 14–17 with fewer obligations.

* The twelve core rays are still the four required survivors. Each additional
  nonhorizontal ray apart from $x$ belongs to a required basis at its unique
  pole. The pairs in the proof refer to just these required alternatives.
  When testing a colouring, a core member that has no required alternative
  pair only needs its survivor covered.
* Orthogonal poles always form a matching. We can demand that one member be
  selected at $x=0$ even for an omitted triangle through $x$ in the extension
  tests of Sections 14–17. The positive quadrant does that. Where a pole is selected
  to disable its pairs, leave its perpendicular pole at zero. If the latter
  has no required alternatives nothing else is owed. At $x=1$ all poles are
  zero as before.
* Every conflict check, including the implications, uses the full set of
  perpendicularities. The arguments never require meeting any additional
  triple of exterior rays. Even in the unit-height case the quadrant selects
  one of the opposite unit copies when their projection line is active,
  whether their triangle at a pole is required or omitted.

This leaves all the counts and extensions in Sections 14–17 intact. The proof of
Proposition 18.2 counts the occurrences of just the five required survivors.

## A deletion certificate for each required basis

**Lemma 19.2.** Let $T=(x,y,z)\in\mathcal B$. In *every* independent
transversal of $\mathcal B\setminus\{T\}$ there is a selected neighbour
of $y$ in a survivor at $x$. Likewise for each permutation of the axes.
Thus each of the three coordinate planes contributes at least one mixed
required basis, in the notation of §18.

*Proof.* The transversal must miss all of $T$, or the family is colourable.
Try adding $y$ and removing all its selected neighbours. If none of the
removed rays lies in a survivor at $x$, no obligation is lost. Indeed any
removed ray $v$ is nonhorizontal relative to $x$ since the only common
perpendicular of $x,y$ is $z$. Its only pole neighbour is $y$. Thus every
required basis containing $v$ and meeting $N(x)$ contains $y$ itself.
This would give an independent transversal of $\mathcal B$, a contradiction.

The neighbour so obtained is in the plane normal to $y$ with both remaining
entries nonzero. Its surviving basis is mixed in frame $T$, since any
orthogonal pair in that plane would require the pole $y$. Conversely every
mixed basis at this plane is a survivor at $x$ and at $z$.

In fact, for fixed $T$, any transversal after deletion of $T$ must select
**three** such rays, one in each plane. A plane represented by a single
mixed ray forces its value to one in every such transversal.

## Exact reconstruction at five survivors

**Theorem 19.3.** Suppose $h_x=5$. The required bases through $x$ are in
bijection with the classes of size at least two of the fifteen projected
occurrences modulo a quarter-turn.

*Proof.* A class of size at least two forces the frame by §18 and Lemma 19.1.
Conversely for any required $T=(x,y,z)$, Lemma 19.2 supplies a contact from
a survivor to each of $y,z$. They are different occurrences in the same class,
since a survivor cannot contain $x$. This proves both directions.

Thus a configuration in general position at $x$, with no repeated class,
is impossible already at the level of five required survivors. A two-entry
class forces both those rays to be selected after deleting its corresponding
basis. Each is the unique contact on its side by the table in §18.

### A local budget including every ray

Let $r=m_x$, $u=|N(x)|-2r$, and $t=b-5-r$. The $t$ required bases at a pole
away from $x$ leave disjoint pairs of alternatives. Let $c$ count the repeated
rays in the survivors ($0\le c\le2$), and let $p$ count their distinct rays
which are also alternatives. Then

$$
n=1+2r+u+15-c+2t-p,\qquad
2r+u+2t-p-c\le14 .
$$

Each of the $u$ other poles must have at least one alternative pair. Each
can have at most one surviving occurrence as a neighbour, since two would
force another required frame through $x$. This includes the case where
its perpendicular pole exists but their triangle through $x$ was omitted.
In particular $u\le t$.

For any class of size $k$ at a required frame through $x$, each side has at
most $\lceil k/2\rceil$ occurrences and at least $\lfloor k/2\rfloor$.
Writing $k_1,\ldots,k_r$ for the repeated class sizes, the union of the
survivors has at most $\sum_i k_i-c+u$ rays that can be alternatives.
Consequently

$$
2(b-5)\ \le\ 14+\sum_i k_i.
$$

These are only necessary conditions. In particular the $h_x$ in this reduction
may be strictly smaller than its value on the full triangle list. The reduction
to a smaller family is useful precisely because it must still obey the
five-survivor bound.
