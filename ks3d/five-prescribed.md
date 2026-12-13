# Prescribing a ray against five disjoint bases

This section is independent of the angular classification.
It works in **real and complex** dimension three, with all
orthogonality constraints, including contacts outside bases.

**Theorem 104.1.** For any five or fewer pairwise disjoint
orthogonal bases and any prescribed ray $q$, an independent
set containing $q$ meets all the bases.

One can use this at $x=1$ after requiring one member of a
pair at a pole, or at $x=0$ with a prescribed pole. We prove
two small facts about binary choices first.

## Four orthogonal pairs

**Lemma 104.2.** Take two choices in each of at most four
pairwise disjoint bases. These pairs have an independent
transversal.

Between two bases at most one combination is forbidden.
Indeed two contacts sharing an endpoint would identify
this endpoint with the third ray of the other basis.
Two disjoint contacts would give a square, impossible by
uniqueness of the common normal. The assumption on the
complete bases matters even though we use only two choices.

For three variables the union bound suffices, since each
constraint rules out one quarter of the assignments. For
four, temporarily add arbitrary single prohibitions on all
missing edges between variables. If one choice occurs in
no prohibition, take it and apply the three-variable case.
Otherwise at each vertex the two choices occur once and
twice. Call them the minority and majority choices. Draw
an arrow towards the neighbour on the minority edge.

Taking all minorities works unless a pair of arrows is
reciprocal. Suppose there is just one reciprocal pair $1,2$.
If one endpoint receives no other arrow, switch it to
majority. Otherwise after relabelling $3$ points to $1$
and $4$ to $2$. Switch both $1$ and $3$. The edge between
them forbids the minority at $3$. The minority at $2$ can
conflict only with the minority at $1$, and the minority
at $4$ only with the majority at $2$. This works.

The only case left has two reciprocal pairs. Then the two
edges inside the pairs prohibit two minorities and all four
cross edges prohibit two majorities. **Every prohibition is
essential**. Deleting an inside edge allows both its
minorities and one majority in the other pair. Deleting a
cross edge allows precisely its two endpoints as majorities.
Thus failure in the original problem would require all four
cross prohibitions to be genuine, a square on the four
majority rays. This proves the lemma.

## Reducing the prescribed problem

If $q$ belongs to a basis on the list, take it. In each
other basis at most one member is perpendicular to $q$,
so Lemma 104.2 applies. The same argument works with up to
four bases even when $q$ is external.

Now let $q$ be external to five disjoint bases. In $r$
of them it rules out one member, leaving $r$ pairs. Call
the remaining $5-r$ bases full. Each reduced pair spans
$q$. Implications between them strictly increase squared
overlap with $q$ by [§12](rooted-bases.md), so in particular
the pairs alone are soluble.

* For $r=5$ this suffices. For $r=4$ take a maximum-overlap
  member of the remaining basis. Its squared overlap is
  at least $1/3$. A conflict returning to it through the
  four pairs has at most five projected directions, so
  Lemma 12.3 would require $1/2\le\cos^5(\pi/5)$, whereas
  $\cos^5(\pi/5)<7/20$.
  Thus this choice extends.
* For $r\le2$ take in one full basis a member with no
  contact to the reduced pairs. Each reduced pair rules
  out at most one candidate. This leaves at least two
  choices in each of the four other bases, so apply
  Lemma 104.2. The same works at $r=3$ if either full
  basis has such a member.

## Three pairs and two full bases

It remains to treat three pairs $P_1,P_2,P_3$ and two
full bases $U,V$, each of whose members contacts one of
the pairs. In each basis the contacts are a bijection to
the three pairs. Index the members accordingly.

At least three of the eight assignments of the pairs are
compatible. Indeed one contact prohibits two assignments.
To leave at most two would require three disjoint sets of
prohibited assignments, one from each pair of variables.
Then at each variable the two incident prohibitions use
opposite choices. Following them around the triangle gives
a directed implication cycle, impossible by strict increase.

Only **one** assignment can block all of $U$, namely that
choosing its three contacts. The same holds for $V$. To
prevent extension when both have an option, these options
must be singletons forming the unique contact $U_i\perp V_j$.
There is at most one such assignment, since leaving just
$U_i$ available already fixes all three binary choices.

Thus failure requires exactly three compatible assignments,
with all three obstructions distinct. Write $000$ for the
one leaving just $U_i,V_j$. The assignments blocking $U$
and $V$ are obtained by flipping bit $i$ or bit $j$
respectively. Hence $i\ne j$, say $i=1,j=2$.
Both $100,010$ work on the pairs, whereas $110$ must fail.
Its only possible conflict is between the two rays labelled
$1$ in $P_1,P_2$. These rays contact $U_1,V_2$ respectively,
which are themselves perpendicular. This is again a square.
Theorem 104.1 follows.

## Consequence at a centre

**Corollary 104.3.** Over either field, if the at most five
surviving bases at $x$ are pairwise disjoint, a KS obstruction
needs at least **two** required bases at neighbours of $x$
away from $x$ itself.

Indeed put $x=1$ and if there is one such basis prescribe
either of its two nonhorizontal members. The theorem supplies
the other choices. They are all compatible with $x$ by the
definition of a survivor. As always the conclusion concerns
an uncolourable family of obligations retaining every edge.
