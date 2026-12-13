# Four prescribed pairs and two full bases

Take six pairwise disjoint bases over either field. Keep
two choices in four of them, each retained pair spanning
the same reference ray $x$ with positive overlap on both
members. Keep all choices in $U,V$. Call a member of $U$
or $V$ available if it extends through the four pairs alone.

**Theorem 107.1.** If all six members of $U,V$ are
individually available, the six obligations have an
independent transversal.

This is one case of prescribing a ray against six disjoint
bases. Here $x$ eliminates one member of each of four
bases and none in the last two. We first give a fact about
binary constraints.

## Requests on three variables

A choice in a further basis requests a value on a binary
variable when it contacts the other value. Thus the choice
is available if its requests can be met. Distinct choices
in the same basis request disjoint sets of variables by
uniqueness of a contact between disjoint bases. In a soluble
binary clause system, if several individually feasible
requests cannot be met simultaneously, two of them are
already incompatible. Indeed the union of their implication
closures must contain complementary values, by the 2-SAT
criterion. Equivalently, incompatibility of two feasible
literals means one implies the complement of the other.
See the closure proof of [§12](rooted-bases.md).

**Lemma 107.2.** Suppose there are three binary variables
with an acyclic implication graph. On each of two sides
there are two options, each with individually feasible
requests taken together. On either side the two sets of
variables used are disjoint. Suppose no option on one side
can have its requests met together with an option on the
other. Then in **every** solution of the binary system at
least one of the four options has its requests met.

No option has empty requests. Suppose one solution blocks
all four. Some variable must block two options, one on
either side. These options request the same literal $c$.
Neither can request just $c$, since the other is feasible.
Thus both request two literals, and both remaining options
are singletons. The two singletons use different variables.
Otherwise they request opposite values on one variable,
so the solution could not block both.

Write the singletons as $a,b$. The double requests must
be $\{\neg b,c\}$ and $\{\neg a,c\}$ respectively, since
either singleton would work together with a double request
containing it. Incompatibility of the singletons gives
$a\to\neg b$. Incompatibility of the double requests gives
$\neg b\to a$ by the two-request criterion. This is a
cycle, proving the lemma.

## A choice with no outgoing implication

The implication graph of the four pairs is acyclic by §12.
A sink literal has no contact to any choice in another pair.
In a counterexample it must contact one member of **each**
of $U,V$.

Indeed select the sink and omit its variable. The three
remaining pairs are unaffected. If neither full basis loses
a choice, [§105](five-restricted.md) suffices because the
three pairs have no implication cycle. If only $U$ loses
a choice, apply §105 with four pairs, including the two
remaining options of $U$. The required directed cycle of
forced pairs must include this last pair, since it cannot
lie in the other three. Yet both its choices are available
through the other three, a contradiction.

No binary variable can be forced in a counterexample.
Its forced choice cannot contact any of the six available
members. Every other variable has at least one choice
compatible with it. If fixing it forces other variables,
fix all forced values. None blocks any full member. At
most three pairs remain, still with acyclic implications.
Once again use §105.

## Two sinks are too many

There are at least two distinct sink literals, since with
only one sink its complement would imply it. Consider a sink
$h$ and the two members $u,v$ it contacts. They both request
$\neg h$. Suppose $u$ has no other request. Any assignment
allowing $v$ also allows $u$. Thus we must have $u\perp v$,
the only contact between $U,V$.

On the remaining three variables, the other two options
of $U$ and the other two of $V$ satisfy the hypotheses of
Lemma 107.2. Indeed they do not use the deleted variable
and any assignment of those three variables extends by
choosing $h$. They have no direct cross contact, so joint
feasibility across sides would already solve the problem.
Now take an assignment of all four variables allowing $v$.
It allows $u$ and by the lemma also a further option from
one side. This again solves the problem, a contradiction.

Consequently on **each** side the member touched by a
sink must use at least two variables. Every member has at
least one request, since otherwise it works with some
available noncontact on the other side. Thus on each side
there is just one member with two requests. All sinks
contact these same two members. Two different rays cannot
both be their unique common perpendicular. This proves
the theorem.
