# Beating one half by completing parity tests on graph states

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

**Partial solution to [PC-90150](https://github.com/OpenRSI-Foundation/physics-commons/issues/1680).**
We give a deterministic polynomial bit-time algorithm for a class
including all graphs of bounded maximum degree, every once-subdivided
graph, and graphs whose low-weight stabilizers span all but logarithmically
many directions. The bounds use fixed parameters. We do not obtain a
uniform positive improvement for all graphs.

For adjacency matrix $A$ over $\mathbb F_2$, the local factor of
a stabilizer with label $x$ is represented by
$P_i(x)=(x_i,(Ax)_i)$. The three nonzero pairs are $X,Y,Z$ as in
the problem. Call a label light if at most $k$ of its local factors
are nonzero. As required, a setting reads all compatible checks,
including their signs. It rejects syndrome $w$ iff some readable
label $x$ satisfies $w\cdot x=1$.

**Criterion.** Fix integers $k\ge1$, $b\ge1$ and $h\ge0$. On
an input of size $n$, use at most $h$ rounds of the following reduction.
Stop successfully as soon as each connected component has at most
$m=b\lceil\log_2 n\rceil$ vertices. In each round, on the current
induced graph, use one of the following two rules:

1. Take the standard unit labels of all vertices of degree less than $k$.
2. Take a basis of the span of **all** light labels.

Put these rows in a matrix, choose independent pivot columns by
scanning from the left, and delete the corresponding vertices.
Use the original order of the undeleted vertices. An empty pivot
set gives no progress. The criterion holds if any sequence of
the two rules succeeds. This can itself be checked deterministically
in polynomial time: there are at most $2^h$ full sequences and
it suffices to enumerate binary labels of Hamming weight at most $k$,
since any 1 is already a nonidentity site. Use a basis consisting
of light labels selected greedily in rule 2.

**Theorem.** On all graphs satisfying the criterion, a deterministic
algorithm outputs a list of at most $C_{k,b,h} n$ distinct settings
with nonnegative rational weights summing to one and verification gap
at least
$$
 \frac12+\frac{1}{10}\left(2^{-3k-2}\right)^h .
$$
The constants do not depend on the graph or $n$. No decomposition or
promised generating family needs to be supplied.

For maximum degree $\Delta$ use $k=\Delta+1$, $h=1$. For one new
vertex on every edge of any simple graph use $k=3$, $h=1$: the
first rule deletes at least all new vertices, leaving an independent
set. By the second rule it also suffices that the span of light
labels have codimension at most $m$. In a clique, for example,
the sums of pairs of unit labels are light at $k=2$ and span
the even-weight subspace.

## 1. Obtaining a bonus on a subspace

Call a list on binary vectors $\varepsilon$-biased if, with uniform
multiplicities, the expectation of every nonconstant linear sign
$(-1)^{a\cdot x}$ has absolute value at most $\varepsilon$.
In particular any consistent affine system of rank $r$ occurs with
probability at least $2^{-r}-\varepsilon$. Indeed expand the indicator
as the product of $r$ independent-constraint indicators
$(1\pm(-1)^{a\cdot x})/2$; all terms except the constant involve
nonconstant signs. Section 4 gives a deterministic construction of
length linear in the dimension for fixed $\varepsilon$.

For a current graph of order $N$, make such a list of vectors
$(x,u)$ in dimension $3N$; $u$ consists of one auxiliary binary
pair $u_i$ per site. The setting at $i$ is $P_i(x)$ when nonzero.
Otherwise use $u_i$ if nonzero, and $X$ as default. Call this
the primary protocol. For every nonzero $w$ its rejection is at
least $(1-\varepsilon)/2$ just from testing $x$.

Suppose some light $y$ has $w\cdot y=1$. There is an additional
**disjoint** rejection event. Require $w\cdot x=0$, and for every
site in the support of $y$ require
$$
 \det(P_i(x),P_i(y))=0,\qquad u_i=P_i(y).
$$
These affine conditions are consistent (use $x=0$ and the indicated
auxiliary bits). If $y$ has weight $d$, their rank is at most $3d$:
there are $1+d+2d$ scalar conditions, but the determinants sum to
$x^TAy+y^TAx=0$ by symmetry of $A$. At each specified site the
first pair is either zero or equal to the second. In either case
the actual measurement reads $y$. Thus, writing $\eta=2^{-3k}$,
the primary rejection bound improves to
$$
 \frac12+\eta-\frac32\varepsilon .
$$
This is a simultaneous bound: the list and completion do not use
$w$ or select $y$. The witness can be different for each syndrome.

## 2. Deleting the pivot sites

Let $W$ be the subspace from the chosen rule, $I$ its pivot sites
and $R$ the remaining sites. If $w\ne0$ annihilates $W$, then
$w_R\ne0$: otherwise the invertible pivot matrix would kill $w_I$.
A test on the graph induced on $R$ lifts by setting $Z$ on $I$.
In fact a readable label on $R$ extends by zero on $I$; the
remaining local pairs are unchanged at $R$ and can only be identity
or $Z$ at the deleted sites. Its pairing with $w$ is
the child pairing. The lift works for every syndrome with
$w_R\ne0$.

Suppose the child protocol has gap at least $1/2+g$ with
$0<g\le1/10$. Use its lift with probability $\alpha=\eta/2$,
and otherwise use the primary protocol with
$\varepsilon=\alpha g$. When the child is empty take $g=1/10$
and the all-$Z$ setting as the lift. For a syndrome annihilating
$W$ the rejection is at least
$$
 (1-\alpha)(1/2-\varepsilon/2)+\alpha(1/2+g)
 \ge 1/2+\alpha g/2.
$$
Otherwise a light label in the chosen basis pairs to one. Even
discarding the child contribution completely gives at least
$$
 (1-\alpha)(1/2+\eta-3\varepsilon/2)
 \ge 1/2+\alpha g/2
$$
since $\eta\le1/8$ and $\varepsilon\le\eta/20$.
Thus each reduction costs at most a factor $\eta/4$ in the
guaranteed excess over $1/2$.

## 3. The residual protocol

On a connected component of size $r\le m$, enumerate all $3^r$
settings and $2^r-1$ nonzero syndromes. Compute the rejection matrix
by binary elimination using the question's definition. Theorem 1
and Appendix A of [Li, Wu, Li and Zhu](https://arxiv.org/pdf/2612.17315v1)
give existence of a Pauli protocol of gap at least $2/3$ if the
component has an edge; an isolated site admits gap one by $X$.
Only existence is needed.

Initially give each nonzero syndrome weight one. At each of $100m$
steps choose a setting maximizing rejected weight, breaking ties
in fixed order. By averaging, it rejects at least $2/3$ of current
weight. Multiply the weights of **unrejected** syndromes by $4/3$.
The total thus grows by a factor at most $10/9$ per step. A syndrome
missed at least $40m$ times would have weight at least $(4/3)^{40m}$,
which exceeds $2^m(10/9)^{100m}$ since
$(4/3)^{40}>2(10/9)^{100}$. This is impossible. Uniform sampling
of the resulting list gives gap at least $3/5$.

Combine the component lists by concatenating their respective
settings at the **same** index. A nonzero syndrome has a nonzero
component; readable labels in it extend by zeros across all other
components. So this list of length $100m$, without any Cartesian
product, still has gap at least $3/5$. This proves the base case
$g=1/10$ of Section 2. The enumeration costs polynomial bit time
since $6^m$ is polynomial and the weights have $O(m)$ bits after
clearing a common denominator.

## 4. Constructing the biased list without a coding oracle

Here are details to make the deterministic time and length explicit.
We use the familiar concatenation of polynomial evaluation with a
balanced binary inner code. Let $D=3N$ and $0<\varepsilon<1$ be
the required rational bias. Write $\delta=\varepsilon/2$.
Choose the smallest positive integer $a$ with
$$
 2^a\ge \lceil D/a\rceil/\delta .
$$
Write $K=\lceil D/a\rceil$. Over the field with $2^a$ elements,
view the $D$ bits of a message (padded by zeros) as coefficients
of a polynomial of degree at most $K-1$. Evaluate at every field
element. A nonzero message has fewer than a fraction $\delta$
of zero evaluations. The field can be built in polynomial time by
testing monic binary degree-$a$ polynomials for irreducibility by
trial division. For existence, the $2^a$ distinct roots of
$X^{2^a}-X$ in its splitting field form a field. Elements of
degree $j<a$ solve $X^{2^j}=X$, so there are at most
$\sum_{j=1}^{a-1}2^j<2^a$ elements of smaller degree.
An element of degree $a$ supplies the required irreducible polynomial.
Here $2^a a=O_\delta(D)$ by minimality, since for $a>1$,
$2^{a-1}<\lceil D/(a-1)\rceil/\delta$ and $a=O_\delta(\log(2D))$.

For the inner code on $a$ bits let $M=\lceil16(a+1)/\delta^2\rceil$,
$R=1+\delta/2$. Choose $M$ binary columns in succession. For each
nonzero $a$-bit symbol $v$ let $S_v$ be the running sum of
$(-1)^{v\cdot z}$ over chosen columns $z$. Choose the next column
to minimize the resulting potential $\sum_{v\ne0}(R^{S_v}+R^{-S_v})$
by enumerating the $2^a$ options. Uniform random choice multiplies
the potential in expectation by $(R+R^{-1})/2\le e^{\delta^2/8}$,
so the final potential is at most
$2^{a+1}e^{M\delta^2/8}<R^{M\delta}$, using
$\log R\ge\delta/4$. Hence $|S_v|<M\delta$ for every nonzero $v$.
Comparisons are exact rational arithmetic with polynomial bit length.

Compose each inner parity with each evaluation map. Each resulting
bit is a binary linear functional of the original message; compute
its column by evaluation on unit messages. The signed average
on a nonzero message is bounded in absolute value by
$\delta+\delta=\varepsilon$, counting zero symbols pessimistically.
There are $2^a M=O_\varepsilon(D)$ columns. These are the list
vectors for Section 1. For clarity, the inner-code procedure is
intended as an asymptotic construction, with large constants.

Across at most $h$ rounds the biases are bounded below by a positive
constant depending only on $k,h$. Each primary list has length
$O_{k,h}(n)$ and we **mix** lists, never multiplying their lengths.
The residual list uses $100m=O_b(n)$ entries. All branch probabilities
are rational, and denominators from the uniform lists and the
bounded number of mixtures have polynomial bit length. Merge equal
settings by summing weights. This proves all claims.


## 5. Dense examples and limits of the criterion

More generally, suppose $A=B+E$ over $\mathbb F_2$, where every
column of $B$ has at most $\Delta$ nonzero entries and
$\operatorname{rank}(E)\le r$, for fixed $\Delta,r$.
Then $h=1$, $k=(\Delta+1)(r+1)$ and $b=\max(1,r)$ suffice.
In fact, choosing a basis of columns of $E$ expresses each other
column using at most $r$ columns. The resulting dependencies form
a basis of $\ker E$, each using at most $r+1$ sites. On these
labels $y$ we have $Ay=By$; counting the union of the sites of
$y$ and $By$ proves lightness. Thus rule 2 leaves at most $r$
vertices. In particular the result includes complements of
bounded-degree graphs: take the all-ones matrix as $E$ and add
the identity to the sparse adjacency for $B$. The algorithm need
not find $B$ or $E$.

In contrast, for any fixed parameters, a uniform random graph
asymptotically almost surely fails the criterion. For each fixed
nonzero $x$ on $d\le k$ vertices, entries of $Ax$ off its support
are independent fair bits, since they use disjoint sets of edges.
The probability that $x$ is light is at most
$2^{-(n-d)}\sum_{j=0}^{k-d}\binom{n-d}j$.
Even after summing over all such labels the bound tends to zero.
The graph is connected with probability tending to one, since the
probability of a disconnect is at most
$\sum_{s=1}^{\lfloor n/2\rfloor}\binom ns2^{-s(n-s)}=o(1)$.
Thus neither rule starts in general. This is a limitation of the
criterion, not an impossibility result for the question.
