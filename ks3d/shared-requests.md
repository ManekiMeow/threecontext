# When the four requests share variables

Take [§107](two-full-bases.md) with no forced value on the
four pairs. Suppose two members of each full basis $U,V$
are available, as in [§108](separate-requests.md).

**Theorem 109.1.** For a failure of extension, the four
available members must use **exactly three** variables.
Up to exchange of sides and numbering, their requests are
$$
 U_1:a,\quad U_2:b,\qquad V_1:\neg a,\quad V_2:d,
 \qquad p_a<1/2 .
$$
There must be a direct contact $U_2\perp V_1$. The binary
implications require $d\to\neg a$ and $d\to\neg b$, but
$b$ and $\neg a$ have a common extension. In particular
the obstruction cannot come solely from the four pairs.

As in §108 each of the four members uses one variable.
The unavailable member on either side has requests on
the two variables left over on that side. If it is
impossible, a shortest conflict goes between those two
variables. Indeed both requests are individually feasible.
Internal variables cannot repeat, since passing between
opposite literals of one variable would force a value.
We use $u=p_{U_0},v=p_{V_0}$ for these unavailable
probabilities, with $u,v\le B_5<7/27$ as in §108.

## One shared variable

Four distinct variables are excluded by §108. If the two
sides used the same two variables, their unavailable
members would both make requests on the other two.
There is at most one impossible combination on two unforced
variables by acyclicity, as in §108. The two members would
therefore have the same two perpendicular rays, impossible.

Let $U_1,V_1$ use the shared variable. Suppose they both
request $a$. The two members must be perpendicular since
$a$ occurs in a solution. They complete $\neg a$ to a basis,
so $p_{U_1}+p_{V_1}=p_a$. The other two requests $b,d$
are incompatible with $a$ and each other. Therefore
$$
 p_{U_2}+p_{V_2}<p_b+p_d\le\min(1,2-2p_a),
 \qquad u+v>1/2.
$$
Both $u,v$ must exceed $1/5$. Thus their shortest returning
conflicts use all four pairs by Lemma 12.3. In the one for
$U_0$, the internal sequence starts and ends at $d$'s
variable and the fourth variable, in some order. Its two
intermediate variables are those of $a,b$. Hence $a,b$
are directly perpendicular, since their incompatibility
is the only impossible combination on these two variables.
Likewise $a\perp d$ from the other return.

Read the first sequence starting at the variable of $d$.
It cannot next use $a$ and then $b$, as the two contacts
would both use $a$, whereas passage across its pair
uses opposite members. Thus the first step connects
the variables of $d,b$, giving $d\perp b$. Now $a,b,d$
form a basis, contradicting $p_{U_1}+p_{V_1}=p_a$ and
$p_{U_2}+p_{V_2}<p_b+p_d$ since $u+v<1$.

## An implication on one side needs a probability above half

Suppose the two requests of $U$ are $a,b$ and $b\to a$.
We show $A=p_a>1/2$. Take a shortest implication path
between these literals using $m\le3$ edges. If $u>1/5$
then $m=1$. Indeed the returning conflict of $U_0$ must
then use all four variables and the middle two are precisely
those of $a,b$. The only impossible combination is
$b,\neg a$, so the implication is direct.

Assume $A\le1/2$. Set $H_y^2=p_y/(1-p_y)$. Follow the
implications from $U_2$ to $b$ and on to $a$, then take
the reverse of the projected step from $U_1$ to $a$, and
close with the contact $U_1\perp U_2$. This is a cycle
of $m+3$ projected directions. Its cyclic product of inner
products is real negative with modulus
$$
 \frac{H_{U_2}}{H_a}\frac{H_{U_1}}{H_a}
 H_{U_1}H_{U_2}
 =\frac{H_{U_1}^2 H_{U_2}^2}{H_a^2}.
$$
This uses representatives with positive overlap on $x$,
as in [§12](rooted-bases.md), so the reverse step has
the same positive real factor. By the proof of Lemma 12.3
this product is at most $C_{m+3}$ from §106.

Both $p_{U_1},p_{U_2}$ are below $A$ and sum to $1-u$.
Their product is at least $(1/2)(1/2-u)$. Dividing the
product by itself plus $u$ gives
$$
 \frac{1-2u}{1+2u}
 \le H_{U_1}^2 H_{U_2}^2\le C_{m+3}.
$$
For $u\le1/5$ the left side is at least $3/7>27/64=C_6$.
Otherwise it exceeds $13/41>1/4=C_4$ and $m=1$.
This proves the claim.

## The surviving contact

Now the shared requests are $a,\neg a$. If $p_a\le1/2$
the implication $b\to a$ is impossible, so an assignment
allows both $U_2,V_1$. They must contact. Reflection shows
that $p_a=1/2$ would require a second contact, impossible.
Thus choose the orientation $p_a<1/2$. Neither $U_1$ nor
$U_2$ can contact $V_2$, so its request $d$ implies both
$\neg a$ and $\neg b$. This proves the theorem.

The unused variable, say $z$, must participate in both
returns. The impossible requests of $U_0$ use the variables
of $d,z$, and those of $V_0$ use the variables of $b,z$.
The conclusion is a necessary pattern only.
