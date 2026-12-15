# A lower bound from an open wall for exponential first-passage percolation

For independent rate-one exponential weights on the **undirected** nearest-neighbor edges of $\mathbb Z^2$, let $T_n$ be passage time from the origin to $(n,0)$. The new bound on the deterministic time constant is

$$
\mu=\lim_{n\to\infty}T_n/n > 394763709667/10^{12}.
$$

The submitted interval weakens the strict inequality to a closed one. It keeps the [catalogue](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2) upper endpoint $503/1000$ from [Alm and Parviainen (2002)](https://doi.org/10.1017/S0963548302005266). Only the lower endpoint is new. For comparison the lower endpoints in [#560](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/560) and [#897](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/897) are $0.3843339737$ and $0.386100871098764$.

Run `python3.12 -I run.py`. It needs only the standard library and the constants in the program. It evaluates 75,981 contacts and 54 end cases on integer step functions, computes their maximum and uses exact fractions through the final rounding. The argument below explains why these finite tests suffice. No search result, saved table, hash match or simulation is needed at run time.

## 1. From the full lattice to one rectangle

Put $N=2L$. Denote by $U_L$ the mean distance from $0$ to $(N,0)$ inside $[-L,3L]\times[-L,L]$, divided by $N$. For $s>0$ we use

$$
\mu\ \ge\ \frac{\log(1+s)}s U_L-\frac{\log(8L)}{sL}. \tag{1}
$$

The input is a moment bound. If $X$ is the minimum over a nonempty finite collection of sums of independent Exp(1) edge weights, with each edge used at most once **within each sum**, then

$$
\mathbb E e^{-sX}\le (1+s)^{-\mathbb E X}. \tag{2}
$$

Different sums may share edges. A proof is included in the appendix.

Fix any vertex on the boundary of the radius-$L$ square about the origin. The mean distance to it within that square is at least $L U_L$. Indeed, rotate or reflect so it is $(L,j)$. Concatenate a shortest restricted path to this vertex with a shortest path to $(N,0)$ in the reflected square. The two expectations agree by symmetry and the concatenation lies in the rectangle.

Erase loops from a walk to $(kL,0)$, then mark successive first hits of the radius-$L$ square boundary centered at the last mark, beginning at the origin. There are at least $k$ hits by the triangle inequality in the sup norm. Keep the first $k$ segments. At most $(8L)^k$ lists of exits are possible. For a fixed list take the minimum $X$ over all such prefixes using no edge twice in the **entire prefix**. This family is finite since it stays in a finite union of squares. Skip empty families. Every competitor costs at least the sum of the $k$ restricted distances, so $\mathbb E X\ge kLU_L$. This uses linearity of expectation even when squares overlap.

Each walk dominates a prefix minimum, hence its infimum dominates the minimum across lists. By Jensen, summing (2) over lists gives

$$
e^{-s\mathbb E T_{kL}}\le\mathbb E e^{-sT_{kL}}
 \le (8L)^k \exp(-kLU_L\log(1+s)).
$$

Take logs and use $\mathbb E T_{kL}/(kL)\to\mu$ by the [subadditive time constant theorem](https://arxiv.org/pdf/1511.03262#page=8). The straight path has finite mean.

## 2. A faster comparison on a finite set

There are $W=2L+1$ rows with open ends. At profile $h$, take as sources all rectangle vertices up to and including column $h_r$ in row $r$. Start at the flat profile zero. Stop as soon as **any** height reaches $N$. Before stopping, the outgoing edges from this set give these moves with multiplicity.

* A row of height $i$ can increase to $i+1$.
* For each adjacent row at height $j>i$ it can increase to any integer $z$ with $i<z\le j$.

A jump fills all intervening sites for free. Each move has rate one. Distinct edges leading to the same profile still count separately.

To justify the direction, let $M(A)$ be the expected rectangle distance from a deterministic source set $A$ to $(N,0)$. For the $d$ boundary edges of $A$ let $A_e$ add the far endpoint of $e$. The minimum boundary weight has mean $1/d$ and a uniform winner. Subtract the minimum from every boundary weight. In this residual field the winning edge is free. The original distance equals the minimum plus the residual distance from $A_e$ for the winning $e$. For one inequality keep the suffix at the last departure from $A$. For the other, truncate a residual path at its last visit to $A$, or prepend the winning edge if the path avoids $A$. The winning edge now joins two sources, so its residual value is immaterial and can be resampled. Memorylessness restores independent Exp(1) weights on all other boundary edges, and the remaining weights were untouched.

Writing $h^e$ for the profile after filling, this gives
$dM(A)=1+\sum_e M(A_e)\ge1+\sum_e M(A(h^e))$.
Define $m=0$ at stops and $d\,m(h)=1+\sum_e m(h^e)$ elsewhere. Total height increases at every move, so backward induction gives $m(h)\le M(A(h))$.

Suppose $F\ge N$ at stops, $F(0)\le B$ and $\mathcal L F=\sum_e(F(h^e)-F(h))\le r$ elsewhere, with $r>0$. Summing the successor inequalities proves inductively that $N-F(h)\le r\,m(h)$. The initial sources include the origin, giving

$$
U_L\ge\frac{N-B}{Nr}. \tag{3}
$$

## 3. The potential and the two sides of a row

Let $p$ be the symmetric probability on $[-9,9]\cap\mathbb Z$ specified by `MASS[abs(j)] / D`, $D=10^{17}$. With independent auxiliary steps of this law and sums $S_0=0,S_1,\ldots$, set

$$
F(h)=\mathbb E_S\max_{1\le r\le W}(h_r+S_{r-1}).
$$

This deterministic function dominates each $h_r$ by centering. At the flat start the maximum for one row is zero. Adding a row at the front gives the law of $\max(0,X-J)$ for the previous maximum $X$ and an independent step $J$, using symmetry. Its second moment is at most $\mathbb E X^2+\sigma^2$, where $\sigma^2=\sum_j j^2p_j$. Thus $F(0)^2\le(W-1)\sigma^2$.

For integer $t$ write $s_i(t)=\mathbf1_{t\ge i}$, $e(t)=1$, $K_i f=s_i f$, $Pf(t)=\sum_jp_j f(t+j)$ and $G_i=K_iP$. The message of a list is $f_h=G_{h_1}\cdots G_{h_W}e$. For a nonempty list this is the CDF of the maximum above, by the same recursion. The empty message is $e$. Hence $F(h)=\sum_t(s_0(t)-f_h(t))$ for nonempty lists, with finite support of the difference.

Use $\langle f,g\rangle=\sum_t f(t)g(t)$ when the product has finite support. At a row of height $i$, let $a,b$ be the messages on its two sides, nearest rows first, excluding the row itself. Changing $i$ to $x>i$ changes the potential by

$$
\langle Pa,(K_i-K_x)Pb\rangle
 =\sum_{i\le t<x}(Pa)(t)(Pb)(t).
$$

Indeed, subtract the two CDFs and move the prefix operators across the pairing, using the symmetry of $P$ and $Pe=e$. The difference of cutoffs has finite support. Summing over moves from a neighbor at $j>i$ counts each $i\le t<j$ exactly $j-t$ times.

## 4. Cancellation and the finite certificate

Set $U_k f(t)=f(t+k)-f(t-k)$, $c_k=$ `SHIFT[k-1] / D`,
$v=\sum_{k=1}^9 k c_k$ and $N_i=\sum_{k=1}^9 c_k(U_k K_i-K_i U_k)$. The arrays `Y` and `Z` divided by $D$ give the strict upper triangles of two skew-symmetric matrices on offsets $-3,\ldots,4$ in lexicographic order. Translate both indices by $i$ to form $Y_i,Z_i$, extending them by zero. A one-sided term is

$$
E_i(a,b)=2(Pa)(i)(Pb)(i)+4\langle Pa,Y_iPb\rangle
       +4\langle a,Z_i b\rangle-\langle Pa,N_iPb\rangle .
$$

For neighboring heights $i,j$, now let $a,b$ be the outside messages excluding **both** rows, with $a$ on the side of $i$. Put

$$
\begin{aligned}
B_{ij}(a,b)&=E_i(a,G_jb)+4\sum_{i\le t<j}(j-t)(Pa)(t)(PG_jb)(t),\\
C_{ij}(a,b)&=B_{ij}(a,b)+B_{ji}(b,a).
\end{aligned}
$$

Each exposed end contributes $E_i(a,e)$ for its inside message $a$. Summing the $W-1$ contacts $C$ and the two ends gives $4\mathcal L F-4v$. To see this, group the two sides of each row. They exchange the arguments of $E_i$, cancelling both skew terms and giving four times the horizontal increment. The two vertical terms count the actual vertical moves. For the remaining term write $J(a,b)=\sum_k c_k\langle Pa,U_k b\rangle$. Commutation of $P$ with shifts and symmetry of $P$ give

$$
\langle Pa,N_i Pb\rangle=J(a,G_i b)-J(G_i a,b).
$$

Here $U_k b$ has finite support. The commutator is symmetric, so both sides contribute the same value. Traversing the list once, the differences telescope across cuts from $J(e,f_h)=2v$ to $J(f_{\rm reversed},e)=0$, since summing $U_k$ of a CDF gives $2k$. Thus any common upper cap $\eta$ on contacts and ends gives

$$
r=v+(W+1)\eta/4. \tag{4}
$$

**Reduction to steps.** Nonempty exterior messages are finite convex combinations of $s_x$, and the blank is constant one. By bilinearity it suffices to check steps and blanks. By translation and exchanging rows with their messages take $(i,j)=(-d,0)$ for $d\ge0$. Translate a single end to height zero.

**Large gaps.** If $d\ge18$, $PG_0 b$ vanishes below $-9$. The low row's horizontal, convolved skew and commutator terms read this factor only at $t\le-d+8<-9$. Its direct skew reads $G_0 b$ at $t\le-d+4<0$. In the vertical sum only $-9\le t<0$ can contribute. On the high row there is no vertical sum. Its cutoff $K_{-d}$ sees only levels at least $-18$, so it acts as the identity. This proves equality with the $d=18$ contact with exterior messages fixed in absolute coordinates.

**Exterior support.** For $0\le d\le18$ the horizontal, skew and crossing terms of the face at $i$ use levels from $i-9$ to $i+8$. The vertical sum may also use $i\le t<j$. Reading an input through $P$ expands by nine on each side, and through $P G_j$ by at most eighteen. Thus all exterior reads lie in $[-d-27,26]$. A threshold at the left endpoint equals the blank on these reads. A threshold above 26 yields zero, which the program also allows. The same argument with $d=0$ covers the ends. There are $\sum_{d=0}^{18}(54+d)^2=75981$ ordered contacts and 54 end tests.

**Integer units.** In `face` the four arguments `a, pa, b, pb` store $s_x,D P s_x,D G_j s_y,D^2P G_j s_y$. For the end substitute $D e,D^2e$ in the last two slots and set $j=i$. The crossing contribution of $[U_k,K_i]$ has entries $+1$ at $(t,t+k)$ and $(t+k,t)$ for $i-k\le t<i$ and zero elsewhere. This explains the two products with the same sign. All terms are evaluated in units of $D^{-4}$. The largest end is zero. The maximum contact occurs at $(d,x,y)=(5,8,12)$ and gives

$$
\eta=\frac{29687115264104040467900581099648725168575808529642816411}{10^{68}}.
$$

## 5. Reading out the bound

Use $L=2111398000$, $B=84120288190/10^6$ and $s=2376872/10^{10}$. The program obtains $\sigma^2=1.67571980391099542$ and $v=2.53219500644823747$ from the arrays. It checks $0<B<2L$ and $B^2\ge2L\sigma^2$.

For $x\ge0$ let $u=x/(2+x)$. The positive series for $2\operatorname{artanh}(u)$ gives $A(x)=2(u+u^3/3+u^5/5)\le\log(1+x)$. The exponential series through degree 13 at $t=0.6931471808$ already exceeds two, so $\log 2<t$. The rational comparisons in `lower` verify

$$
a=2376589568727/10^{16}\le A(s),\qquad
\log(8L)\le 34t-A(2^{34}/(8L)-1)\le h=2355005769/10^8 .
$$

Combining (1), (3) and (4) gives

$$
\mu\ge q=\frac{a(2L-B)/(2r)-h}{sL}>394763709667/10^{12}.
$$

The program rounds $q$ down in integer arithmetic and checks strictness. The excess exceeds $8.5\times10^{-13}$. The coefficient search only proposed the witness. All verification uses integers and rational numbers.

## Appendix. Moment bound for shared edges

Here is a derivation of (2) for the finite families needed above, following [the earlier moment argument](https://github.com/astandrik/eden-fpp-lean/releases/tag/eden-kernel-v3). Cap $X$ at $H>0$ to form $Y$. Given all but one nonnegative weight $x$, $Y$ is $b+\min(x,A)$ with $0\le A\le H$, since every option has slope zero or one in that weight. Write $\operatorname{Ent}(f)=\mathbb E(f\log f)-\mathbb E f\log\mathbb E f$.

For $\lambda<0$ put $R=1-\lambda$, $y=e^{-RA}$, $M=1-y+Ry$, $C=\lambda+R\log R$. For $f=e^{\lambda\min(x,A)}$, direct integration gives $\mathbb E f=M/R$ and $I=\int_0^A x e^{-Rx}\,dx=(1-y-RAy)/R^2$. Consequently

$$
R(CI-\operatorname{Ent}(f))=M\log M-yR\log R+(1-R+\log R)y\log y.
$$

At fixed $y$ the right side vanishes at $R=1$. Its derivative is $y[\log(M/R)+(1/R-1)\log y]\ge0$ by concavity of log applied to $M/R=(1-1/R)y+1/R$. Therefore $\operatorname{Ent}(f)\le CI$.

Restoring the factor $e^{\lambda b}$ multiplies both sides by it. When $x<A$ this edge belongs to every minimizing option. The charged weights over all such edges therefore sum to at most $Y$, including when the cap wins. Applying [entropy tensorization, Proposition 2.7](https://arxiv.org/pdf/1401.0917#page=10) to the independent edge coordinates yields
$\operatorname{Ent}(e^{\lambda Y})\le C\mathbb E[Y e^{\lambda Y}]$.

Write $g(\lambda)=\log\mathbb E e^{\lambda Y}$. Boundedness justifies differentiation. Then $\lambda g'-g\le Cg'$. For $u=-\log R<0$ and $h(u)=g(1-e^{-u})$ this says $uh'(u)\le h(u)$. Thus $h(u)/u$ is nonincreasing with limit $\mathbb E Y$ at zero. Multiplying by negative $u$ gives $h(u)\le u\mathbb E Y$. Finally let $H$ increase to infinity. The exponential is bounded by one and any one fixed route has finite mean. Taking $\lambda=-s$ proves (2).

## Contributions

Anton Standrik directed the investigation. Codex developed this filled-row potential, the coefficient search and the exact evaluator. OpenResearch assisted with internal checks. The scalar message and commutator construction draws on [s-d-h's work in #735](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/735). The filled-row approach builds on earlier work by [mrcoven94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/709) and the [earlier lower-bound submissions](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/560). This package asks for review of the lower comparison and its exact computation only.
