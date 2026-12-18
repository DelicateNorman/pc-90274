# Dense jamming on the square torus

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90274 / Partial solution / 18 December 2026

## 1. Result

Let $L$ be even, $N=L^2$. On the nearest-neighbor square torus let $X$
be the size of the independent set obtained by accepting every available
vertex in a uniform random permutation. Let $Y$ be the size of a uniform
maximal independent set (MIS), with no weighting by the number of orders.
Maximal means that every unoccupied vertex has an occupied neighbor.

**Theorem.** For some $c>0$, for all sufficiently large even $L$ and
all integer cutoffs in the specified ranges,
$$
\begin{aligned}
 \Pr(Y\ge j)&\le e^{-cN}\Pr(X\ge j)
   &&(0.3311\le j/N\le 1),\\
 \Pr(X\le j)&\le e^{-cN}\Pr(Y\le j)
   &&(j/N\in[0,0.297]\cup[0.3311,0.363]).
\end{aligned}
$$
In particular this settles the upper-tail half of [1] in full, including
every threshold at or above $N/3$. The lower-tail interval
$(0.297,0.3311)$ in density remains open. Our proposal [1] covered the
ends through $0.282$ and from $0.432$, and the middle interval
$[0.3311,0.34779]$. The related comparisons on paths and cycles in [2]
do not give an area exponent here.

**Idea for the upper tail.** Put $b=0.363$, $q=9/4$, and use natural
logarithms. Section 2 gives bounds on the static partition function
$Z(z)=\sum_I z^{|I|}$ over all MISs:
$$
\begin{split}
 \liminf N^{-1}\log Z(1)&\ge (\log 24)/15=:s_-,\\
 \limsup N^{-1}\log Z(1)&\le (\log(317/20))/12=:s_+,\\
 \limsup N^{-1}\log Z(q)&\le (\log432)/12=:u.
\end{split} \tag{1}
$$
Crucially $\eta=b\log q+s_- -u>0$. Thus at density $r=j/N\ge b$
Markov's inequality gives
$$
 \Pr(Y\ge j)\le
 \exp\{-N[\eta+(r-b)\log q-o(1)]\}.                         \tag{2}
$$
The dynamic law exceeds density $b$ with high probability. To go further,
we enforce a checkerboard on just a fraction of the torus. Its cost per
extra particle is below $\log q$, so the two bounds separate even where
both tails are rare. In the sparse regime we instead estimate the weight
of each MIS using an operator on chains of constraints.

\newpage

## 2. Static bounds with weighted seams

We adapt the strip methods in [1,3,4]. The choice of different weights on
the inner and outer seam columns is useful: without this rescaling the
finite bound used for (2) can lose the strict gap.

**Lower bound.** Pack $\lfloor L/15\rfloor$ open rectangles of width 14
and height $L-1$, with at least one column of clearance including across
the wrap. Omit one common row. Choose an MIS on each rectangle and extend
the union greedily to an MIS of the torus. Restriction recovers the choices:
every omitted site inside a rectangle is already dominated there.

**Upper bounds.** Use a column matrix $T$ with states $(x,y)$ of disjoint
independent columns of height $L$ (vertical wrap included). A step to
$(y,w)$ has weight $z^{|y|}$ if $y,w$ are compatible and every site of
$y$ is occupied or dominated within the three columns; otherwise zero.
Then $\operatorname{tr}(T^L)=Z(z)$, since columns have fixed labels.
Set $D_{(x,y)}=(zd)^{(|x|-|y|)/2}$ on a diagonal matrix. For
$(z,d)=(1,12/5)$ or $(9/4,2)$,
$$
 Z(z)\le 4^L \rho(T)^L\le 4^L
 \left(\|D T^6 D^{-1}\|_F^2\right)^{L/12}.                \tag{3}
$$
Here $\rho$ is spectral radius. This uses similarity and the Frobenius
norm, with no symmetry assumption or divisibility by 6.

The square counts a pair of weighted eight-column strips with common
first two and last two columns. In a row the paths are
$(0,1,2,3,4,5,6,7)$ and $(0,1,8,9,10,11,6,7)$.
Test independence on both, and test coverage of all non-endpoint labels
in **each** path. The per-occupation weights are $zd$ on 0 and 7, $z/d$
on 1 and 6, and $z$ elsewhere. Indeed before rescaling the shared inner
labels each get $z^2$, the outer ones 1. The factor from $D$ and $D^{-1}$
after squaring is $(zd)^{|x_0|-|x_1|-|x_6|+|x_7|}$ for columns $x_i$.

**Row calculation.** In either network take every independent row $x$.
Let $M(x)$ be the labels missing horizontal coverage on at least one
required test (in the open rectangle test all positions). A state is
$(x,R)$, with $R$ an independent subset of $M(x)$ still needing the
next row. The transition matrix $A$ uses the product of occupation
weights of $x$ (one for the rectangle), with a step to $(y,S)$ exactly if
$$
 x\cap y=\varnothing,\quad R\subseteq y,\quad S=M(y)\setminus x.
$$
Thus each sequence determines requests uniquely, also at a periodic seam.
For the open count start with the row occupying even positions and no
requests, and use terminal vector $v=1_{R=\varnothing}$. This gives
$(A^{L-2}v)_{\rm start}$ choices. For the paired count the norm squared
is $\operatorname{tr}(A^L)$.

With $f=A^{32}v$ (use $v=\mathbf1$ for the paired matrices), the integer
checks in **check.py** give $f>0$ and:
$$
\begin{array}{lrrl}
 &\text{states}&\text{arcs}&\text{entrywise}\\
 \text{open}&21845&461611& Af>24 f\\
 \text{paired},\ z=1&3420&51278& Af<(317/20) f\\
 \text{paired},\ z=q&3420&51278& Af<432 f
\end{array}
$$
Iterate the first inequality; for the other two bound $\rho(A)$ by
$\max_i(Af)_i/f_i$ and the trace by $3420\rho(A)^L$. This proves (1).
The strict sign of $\eta$ follows from
$432^{250}<24^{200}q^{1089}$.

\newpage

## 3. A typical region and a forced region

**Typical region.** Use i.i.d. continuous priorities. For each vertex
take its acceptance indicator when run on the induced diamond of radius
five about that vertex with the same priorities. It is a lower bound on
actual acceptance. Indeed by induction in arrival order, for even
distances restricted acceptance implies actual acceptance, while for
odd distances actual acceptance implies restricted acceptance. Every
even vertex in the diamond has all its neighbors inside; odd boundary
vertices can have extra blockers in the full process.

For a full planar diamond the root probability is at least
$$
 \frac{26202887172999992}{2^{56}}>0.3636>b.               \tag{4}
$$
Here is the finite recursion in **diamond.cpp**. In the remaining root
component $S$ of size $n$, the first vertex is uniform. The root contributes
one, its neighbors zero, and each other choice deletes its closed
neighborhood, leaving a uniform order on the new root component.
Discard all other components. Sum the corresponding integers with
$2^{56}$ for one and divide by $n$, rounding down at each state. This
is a lower bound by induction. The maximum sum $61\cdot2^{56}$ fits
in 64 unsigned bits. Memoization up to square symmetries visits
1,640,027 states. The independent forward count is in Section 6.

Each local variable has range length one. Greedily use at most 221
colors, separating centers at distance at most 10. Within each color the
diamonds are independent. Thus the probability of falling below $b$
times the number of centers is exponentially small in that number.
Indeed for $M$ centered summands of range length $w$ split into $h$
such classes, Hölder over classes and Hoeffding's lemma at argument
$ht$ give a moment bound $\exp(ht^2 w^2 M/8)$. For a one-sided bound
one may center by a common lower (respectively upper) mean bound and
take negative (respectively positive) $t$. This also works with
conditional independence and the same conditional mean bound, conditioning
separately within each class before applying Hölder to the class moments.

**Forced region.** Take a cylinder of $w\ge1$ consecutive columns, full
height $L$, open at the horizontal ends, or take the whole torus.
Either checkerboard class $I$ has size $m=wL/2$ and dominates the rest.
Let $P$ be its probability as the final set in this region alone.
In a reference uniform permutation of $I$, when $t$ vertices of $I$
remain, let $A_t$ be the available count after the preceding choices.
The next actual acceptance is uniform on available sites. Summing the
order probabilities gives $P=E\prod_{t=1}^m(t/A_t)$. An outside site of
degree $k$ is available with probability
$\binom{t}{k}/\binom{m}{k}\le (t/m)^k$. At most $2L$ such sites have
degree below four, all at least one. Jensen twice gives
$$
 -\log P\le \sum_{t=1}^m\log(E A_t/t)
 \le\sum_{t=1}^m\log(1+(t/m)^3+2L/m)\le 2m C+O(L),
$$
where
$$
 C=\tfrac12\int_0^1\log(1+x^3)\,dx\le\tfrac14\log(33\cdot47/32^2)
 <(1/2-b)\log q.
$$
The Riemann sum for the increasing unperturbed log costs at most
$\log 2$ extra. Average $x^3$ on the two half intervals and use concavity;
the strict inequality follows by raising $33\cdot47/32^2$ to power 250
and comparing to $q^{137}$.

\newpage

## 4. Uniformity in the cutoff

Suppose $b\le r=j/N\le 1/2$ and put
$\theta=(r-b)/(1/2-b)$. Choose $w=\lceil \theta L\rceil+100$.
If $w>L-20$, force a checkerboard on the whole torus. Its probability
is at least $\exp(-\theta NC-O(L))$, since $(1-\theta)L\le121$.

Otherwise use the forced cylinder of width $w$ and leave one separator
column on either side. Require the $2L$ separator sites to come last in
the random order. This has probability $\binom N{2L}^{-1}$, at least
$\exp(-O(L\log L))$. The two remaining orders are independent and
uniform, and no edge joins the two regions. In the other cylinder take
the centers obtained by deleting five columns from each end, leaving
$M=(L-w-12)L\ge8L$ full diamond centers. With probability at least
$1/2$ for all sufficiently large $L$, their acceptances give at least
$bM$ particles. The separators cannot undo any acceptance. We have
$$
 wL/2+bM-rN
 = L[(1/2-b)(w-\theta L)-12b]>0.
$$
Consequently, **uniformly** in the indicated cutoffs,
$$
 \Pr(X\ge j)\ge\exp[-\theta NC-O(L\log L)].
$$
Together with (2) and $C<(1/2-b)\log q$, this gives the upper-tail
comparison, for instance with rate $\eta/2$ for large enough $L$.
Above $N/2$ both tails are empty by the perfect matching bound.

**The overlap.** For $0.3311\le j/N\le b$, Section 3 on the full torus
gives $\Pr(X\le j)\le e^{-c_1N}$ for some $c_1>0$. For clarity, we
detail the static input to the middle argument of [1]. Use the fixed
seven-square certificate [5], rechecked for this work. Its upper
statistic on a window equals the number occupied divided by 49, minus
two differences of parallel strip scores divided by 200000. The upper
score in [5] has magnitude at most 30000, so the statistic has range
length at most 2.2. The differences telescope when summed over all torus
translates, giving exactly $Y$ for the sum of the statistics.

The [5] test groups independent fillings that dominate the interior
by the occupied and the still undominated sites of the perimeter.
Within a group, compatibility with the exterior is identical, hence
conditional sampling within a compatible group is uniform. Two consecutive
undominated noncorners on a side are impossible: they would need
adjacent exterior occupations. Among the 373204 groups checked, the
minimum of $(0.3311-\text{group mean})\,49\cdot200000\,|\text{group}|$
is 1562 and the largest size is 144. Therefore every conditional mean
is below $0.3311-10^{-7}$. Greedily color window origins within toroidal
sup distance eight differently, using at most 289 colors. In a single
class, given the complement of its windows, the uniform law factors:
no nearest-neighbor star meets two of them. The class bound of Section 3
gives $\Pr(Y\ge j)\le e^{-c_2N}$ for a fixed $c_2>0$. Thus both reverse
denominators are at least one minus exponentially small errors, giving
both comparisons even at the endpoints.

\newpage

## 5. Sparse configurations: a chain estimate

Fix an MIS $I$ of density $r$. For $v\notin I$ let $k_v$ count its
neighbors in $I$. With $U_i$ independent uniforms on $[0,1]$ (one minus
arrival time at $i\in I$), its dynamic probability is
$$
 p_I=E\prod_{v\notin I}\max_{i\in I,\ i\sim v} U_i.
$$
Every outside vertex must arrive after some occupied neighbor, and by
induction in arrival order these conditions suffice. As in [1],
$\sum k_v=4rN$, $1\le k_v\le4$.

Split the product by **column parity of the outside vertex**. By
Cauchy--Schwarz $p_I\le\sqrt{J_0 J_1}$, where $J_a$ integrates the
product of squared maxima in parity $a$. Within one parity every
variable occurs exactly twice, on opposite neighbors of its occupied
site, either horizontal or vertical. Draw it as an edge joining the
two factors. For even $L\ge 10$ this gives a simple graph without
triangles: each edge is an axial step of length two with unique
midpoint, and three such steps cannot close. A vertex has degree $k_v$.

In such an integral one can always pay the $L^2$ norm of each vertex
function: apply Cauchy--Schwarz in one edge variable at a time to its
two distinct endpoints. The squared integrals accumulate separately.
This works also with parallel edges but not self-loops. Here a degree-$k$
function has norm $\sqrt{k/(k+4)}$. For degree two it is the kernel
$K(x,y)=\max(x,y)^2$, for which we can do better.

On $L^2[0,1]$ the self-adjoint Hilbert--Schmidt operator $K$ has
$$
 \|K\|_{\rm op}\le \left(\sum_i|\lambda_i(K)|^4\right)^{1/4}
 =\|K^2\|_{\rm HS}^{1/2}=(2/21)^{1/4}=:\tau.
$$
Indeed the kernel of $K^2$ for $x\le y$ is
$H=x^3y^2+y^2(y^3-x^3)/3+(1-y^5)/5$; integrating $2H^2$ over that
triangle gives $2/21$. A pure cycle of $m\ge4$ two-valent vertices
contributes $\operatorname{tr}(K^m)\le\tau^m$ by the eigenvalue
$\ell^m$ bound. The trace identity also follows by splitting the
cycle into two paths and pairing their Hilbert--Schmidt kernels.

In every other component follow each maximal chain of degree-two
vertices until it meets vertices of degree one, three or four at its
ends. For distinct endpoints absorb all kernels
successively into the function at one endpoint, at cost at most $\tau$
per kernel in its $L^2$ norm. This applies the operator in one argument
while keeping the others fixed and then integrating their squares.
For a chain returning to its starting vertex, retain one two-valent
vertex and absorb the rest, so there is no self-loop. Such a chain
contains at least one internal vertex since the original graph is
simple. At a degree-$k$ endpoint with $k\ge3$ this costs at most
$\lfloor k/2\rfloor$ retained vertices, since returns use two distinct
incidences. Now apply the edgewise norm inequality to all remaining
functions.

\newpage

## 6. Comparison and reproducibility

After the square root in Cauchy--Schwarz define the costs
$$
 h_k=\tfrac14\log(1+4/k),\quad A=h_1,\quad
 B=-\tfrac12\log\tau=\tfrac18\log(21/2),\quad d=B-h_2>0.
$$
Each two-valent vertex contributes at least $B$ to the lower bound
on $-\log p_I$ except for a loss $d$ per retained vertex. Charge each
loss to its returning endpoint. For $k=3,4$,
$$
 h_k-\lfloor k/2\rfloor d\ \ge\ (2-k)A+(k-1)B .
$$
For $k=1,2$ the right hand side is exactly the corresponding cost after
charging. Summing the affine bound gives
$$
 -N^{-1}\log p_I\ge(2-6r)A+(5r-1)B.
$$
This decreases with $r$, and at $r=0.297$ exceeds $s_+$:
$(25^{218}(21/2)^{485})^3>(317/20)^{2000}$. These checks, including
the two return allowances, are rational after exponentiation. Hence
$p_I Z(1)\le e^{-c_3N}$ uniformly for all $r\le0.297$, for some
$c_3>0$ and all sufficiently large even $L$. Sum over the lower event.
This argument needs no division by a potentially zero tail. Taking the
minimum of finitely many positive rates, reducing it to absorb constant
factors, completes the theorem.

**Checks.** The main finite inputs are generated by **diamond.cpp** and
**check.py**, with the earlier seven-square data of [5] used only for
the overlap. For an independent computation **forward.cpp** rotates
the diamond into the equal-parity sites of an eleven-square and sends
$2^{62}$ units of mass through decreasing component sizes. With $m$
units at a state of size $n$, send $\lfloor m/n\rfloor$ along each
choice and discard the remainder. Success, failure and discarded counts
sum to $2^{62}$, and success alone exceeds $0.3636$ of the total.
**audit.py** rebuilds transitions by enumerating ordered occupied pairs,
weights the destination row, computes the four-cycle integral by the
24 coordinate orders, and tests the weighted norm identity on smaller
strips. See the README for reproduction and limitations.

## References

1. X. Zhang and Z. Cui, [PC-90274, proposal #2661](https://github.com/OpenRSI-Foundation/physics-commons/issues/2661), [earlier partial bounds](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/511286ec6ab84c09f83286a4163bf567a4c0bdd5/squarebias).
2. R. Higuita-Diaz, L. López and A. Roldán-Correa, [Random Sequential Adsorption versus the Uniform Ensemble of Jammed Configurations: Stochastic Dominance on Graphs](https://arxiv.org/pdf/2611.14718v3), Sections 3–5.
3. S. Oh, [Maximal independent sets on a grid graph](https://arxiv.org/pdf/1709.03678v1), Theorems 1–2.
4. G. Wang, A. Barg and N. Kashyap, [The maximal hard-core model as a recoverable system: Gibbs measures and phase coexistence](https://arxiv.org/pdf/2510.19746v2), Section 4 and Appendix D. In particular see D.2 on two-seam cylinders.
5. X. Zhang and Z. Cui, [PC-90246, proposal #2435](https://github.com/OpenRSI-Foundation/physics-commons/issues/2435), [density certificate, fixed code and table](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/511286ec6ab84c09f83286a4163bf567a4c0bdd5/jammed).
