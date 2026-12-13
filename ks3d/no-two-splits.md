# Exactly three splits are necessary

**Theorem 97.1.** The two-pair component of §92 has exactly
three splits.

Suppose it has two. By [§96](paired-walks.md) both copies
at one survivor $i$ split and the untranslated line has
two different alternative pairs in $J$. Use $d=d_i$,
$c=\cos d$, $t=(1+1/c)/2$ and $m=H_{M_i}^2$. Thus
$$
 1/3<c,\qquad T\le F_iG_i\le t^2<4 .
$$

## Which survivor needs the returning chain?

By §94 one endpoint has a conflict back to itself through
pole pairs of $J$ alone. In fact this must happen in $i$.
Otherwise both choices in $i$ are available. Let $v$ be an
unavailable endpoint of $j$ and $w$ its other endpoint.
The two cross chains from $w$ to the two choices in $i$
give $H_w^2\le c_j^2 T/F_i$ exactly as in §93. Thus
$H_v^2\ge F_i/T\ge1/G_i>1/2$, contrary to §91.

Take an unavailable endpoint of $i$ with squared height
$h$. We have $h\ge1/T>1/4$. Its shortest returning chain
therefore needs at least four distinct pole lines. Write
$r$ for the number of pole lines in $J$.

## Counting the remaining lines

The untranslated split costs at least five rays, a pole
and two free pairs. The middle copy costs at least two,
or three unless $M_i$ itself belongs to its split pair.
There can be one paid spacing, supplying one more line
at its baseline cost of three. Every additional line needs
at least one extra ray, even at a double.

* With two doubles $E\le10$, giving $r\le2+10-7=5$.
* With one double $E=9$ and one payment, giving
  $r\le2+1+9-7=5$.

Equality requires the pair containing $M_i$ and excludes
a second pair there. In either case no new interior line
on either copy of $i$ can occur even **outside** $J$.
Indeed such a line costs at least three if $M_i$ is already
paired and at least two otherwise. It spends the remaining
places in the two-double case, or exceeds them in the
one-double case, leaving $r<4$.

## Four lines do not suffice

If $r\le4$, Lemma 12.3 gives
$$
 1/t^2\le h\le\cos^5(\pi/5)<7/20 ,
$$
so $c<17/40$ and $\sin d>9/10$. Pin $M_i$ as in §92.
The two copies of $i$ have at most five pieces after adding
this line. At most one additional cut in the other intervals
can arise, costing at least two of the at most three places
left. Its gain is at most $(1+\csc d)/2<19/18$. Thus an
upper bound for both the pinned ratio and $c^2 T$ is
$$
 Q=\tfrac{19}{18}\cos^5(2d/5)
 <\tfrac{19}{18}\cos^5(9/20)
 <1-2(17/40)^2 .
$$
Here $d>9/8$. This contradicts (2) of §92.

## The fifth line is the middle line

Now $r=5$ and $h\le\cos^6(\pi/6)=27/64$, so $c<1/2$.
No other interior cuts fit, since every remaining line has
to cost just one extra ray. The pinned ratio is at most
$((1+c)/2)^2<9/16$, and hence $m<9/16$.

If the returning chain did not use all five lines, the
four-line estimate would apply. Thus it uses the pair
containing $M_i$. As in §91 the shortest chain must take
the contact with $M_i$ first or last. The cosine of that
step is $\sqrt{hm}<1/2$, so the step has length greater
than $\pi/3$. If $h<7/20$ the preceding pinning argument
already rules it out. Otherwise the odd cycle of §91 must
have six lines, hence retains this contact. By concavity of
log cosine,
$$
 h\le \tfrac12\cos^5(2\pi/15)<7/20 .
$$
This last contradiction proves the theorem.
