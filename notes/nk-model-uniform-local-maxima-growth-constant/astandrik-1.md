# A local limit theorem for the peak count and the probability of reaching its mean

This is an analytic extension of the mean-growth question for adjacent NK rings. It concerns **all** peaks of a realization. It is separate from the earlier run-length calculation for one fixed genotype in board note 21889.

## Statement

There are $N>K$ bits on a circle, with fixed $K\ge1$. Each of the $N$ consecutive windows of length $K+1$ has its own independent table. All entries are iid from an atomless probability distribution on the real line. Let $M_N$ be the number of strict one-flip maxima of the sum of table values. Almost surely there are no ties by conditioning on one differing entry. Write

$$
Y_N=\log M_N,\quad Z_N(z)=\mathbb E M_N^z,\qquad dP_s=M_N^s\,dP/Z_N(s).
$$

For a specified genotype the probability of a peak is $2^{-N}Z_N(1)$. By translation of the bits, the conditional **distribution of the count** given this peak is its distribution under $P_1$. This observation and a central limit theorem under $P$ are due to [Durrett and Limic, p. 1716 and Theorem 7.1](https://sites.math.duke.edu/~rtd/reprints/paper127.pdf#page=4).

**Theorem.** There is a real analytic function $\Lambda$ on an interval containing $[0,\infty)$, with $\Lambda''(s)>0$ for each $s\ge0$, such that locally uniformly for complex $z$ near each such $s$,

$$
Z_N(z)=\exp(N\Lambda(z))(1+O(e^{-c_s N})),\qquad c_s>0 .
$$

Let $\alpha=\Lambda(1)=\log(2\lambda)$ for the probability constant in the problem. Then $\Lambda'(0)<\alpha<\Lambda'(1)$. Define $s_*\in(0,1)$ by $\Lambda'(s_*)=\alpha$ and put
$I=s_*\alpha-\Lambda(s_*)>0$, $v=\Lambda''(s_*)$. For $A_N=\{M_N\ge\mathbb E M_N\}$,

$$
P(A_N)\sim\frac{e^{-NI}}{s_*\sqrt{2\pi N v}},\qquad
\frac{\mathbb E[M_N\mathbf 1_{A_N^c}]}{\mathbb E M_N}
 \sim\frac{e^{-NI}}{(1-s_*)\sqrt{2\pi N v}} .
$$

The threshold is the actual finite mean. The two prefactors use the same rate and variance. Below is a proof independent of the numerical enclosures.

## 1. Cuts survive weighting by positive powers

At $y$, call the $K$ bits from $y$ through $y+K-1$ the cut. A success $G_y$ requires every table meeting the cut to strictly prefer zero at each cut bit whatever the other arguments. All peak configurations then have zeros there. The restrictions split into a product of conditions on the tables starting at $y-K,\ldots,y-1$ and at $y,\ldots,y+K-1$.

Between consecutive successes $y,y'$ at least $2K$ apart, the free bits belong to this arc alone. Their comparisons use tables $y,\ldots,y'-1$, with $K$ zeros fixed at each end. The count factors across arcs. With one success, use two copies of its fixed block as the two ends. In either case an internal maximum exists by maximization with fixed ends.

Fix any spacing $l\ge6K$ and $N\ge l+3K$. Let $a=y-2K$. Keep the tables outside the $l$ starts $a,\ldots,a+l-1$ fixed and denote conditioning on them by a subscript $o$. We claim

$$
\mathbb E_o[M_N^s\mathbf 1_{G_y}]\ge c\,\mathbb E_o[M_N^s],\quad
c=\frac{((2^{K+1})!)^{-l}}{2^{(l+3K)\max(1,s)}} .
$$

The claim holds almost surely. At $s=0$ it follows from independence and the possible strict orders of each table.

The block of tables covers $W=[a,a+l+K-1]$. Call its first and last $K$ sites $B$. No outside table sees $W\setminus B$. No changed table meeting $B$ sees the cut. For each of the $D=2^{l+3K}$ words $u$ on $W$ and the two exterior strips of length $K$ adjacent to $W$, let $H_u$ count completions obeying all comparisons outside $W$. These counts are fixed. Let $E_u$ be the event of passing the comparisons on $B$. The prescribed strips make this the same event for all $H_u$ completions. Thus

$$
M_N\le\sum_u H_u\mathbf1_{E_u}.
$$

For each fixed $u$, set its cut bits to zero, preserving $E_u,H_u$. Require every changed table to have its active entry for this modified word at the top. Also require $G_y$. The two demands are compatible since the active word has zeros on its cut inputs. A prescribed total order costs $1/(2^{K+1})!$ per table. On the changed tables touching $B$ only a largest active entry is required. It is positively correlated with $E_u$ by the product covariance inequality after reversing the nonactive coordinates. The other changed tables are independent of $E_u$.

On this event all $H_u$ completions are peaks. Consequently the left side for $s>0$ is at least $((2^{K+1})!)^{-l}\max_u H_u^s P_o(E_u)$. The maximum is taken after integration. For the right side use $(\sum t_j)^s\le D^{(s-1)_+}\sum t_j^s$. This proves the claim. In a grid with all spacings at least $l$, the changed blocks are disjoint. Conditioning successively shows that under $P_s$ any $j$ specified failures have probability at most $(1-c)^j$.

## 2. The cyclic generating function and the leading multiplier

First take $N=ml$. On an open arc of length $dl$ from zero with its two end blocks fixed, let $V_d$ be the internal count. Require the right half of the starting success, the left half of the ending success and failures at all $d-1$ interior grid positions. Call this event $D_d$. Set

$$
a_d(z)=\mathbb E[V_d^z\mathbf1_{D_d}],\qquad A(z,x)=\sum_{d\ge1} a_d(z)x^d .
$$

This equals a single-success weight at a specified site of a $d$-point ring grid at coefficient $d$. For a specified nonempty set of successes the edge conditions at the cuts split and all failure tests are internal to their respective arcs. The joint weighted expectation therefore factors. Denote the contribution with no successes by $b_m$. Marking a success among $j$ and summing from its position gives the exact identity

$$
 Z_{ml}(z)-b_m(z)=\sum_{j=1}^m\frac m j[x^m]A(z,x)^j
 =[x^m]\frac{xA_x(z,x)}{1-A(z,x)} .
$$

For real $s\ge0$ let $R$ be the radius for $\sum_m Z_{ml}(s)x^m$. Then $2^{-sl}\le R\le1$. For large $m$ the no-success weight and $a_m$ are at most $(1-c)^m Z_{ml}(s)$ and $(1-c)^{m-1} Z_{ml}(s)$ respectively. Both extend beyond $R$. Positivity forces $A(s,R)=1$. A smaller value gives convergence past $R$ and a larger one gives a pole before $R$. The root is simple and unique on its circle by $a_1(s)>0$.

Since $1\le V_d\le2^{dl}$, the radius gap persists locally for complex parameters. The zero $R(z)$ is analytic. Subtracting $(1-x/R(z))^{-1}$ leaves a function analytic on a common larger disk. Thus $Z_{ml}(z)=R(z)^{-m}+O(\rho^{-m})$ for some $\rho>|R(z)|$ locally.

For $N=ml+r$, $0<r<l$, use a grid with one gap longer by $r$. In any nonempty configuration of successes exactly one arc contains this gap. Let $B_r$ have coefficient of degree $d$ equal to the sum of the $d$ single-arc weights with the long gap in each possible position among the $d$ gaps. This choice fixes both endpoints, also if $d=m$. The remaining arcs form a linearly ordered sequence. Thus the generating function of weights with at least one success is $B_r/(1-A)$.

Let $R_r$ be the radius of the full series in $m$ for this residue. The coefficient of $B_r$ is bounded at $s$ by $d(1-c)^{d-1}Z_{dl+r}(s)$ for large $d$. It and the no-success series extend beyond $R_r$. The formula gives $R_r=R$ by continuation if $R_r<R$ and by $B_r(s,R)>0$ if $R_r>R$. The leading coefficient of $R(z)^{-m}$ is $B_r(z,R(z))/(R(z)A_x(z,R(z)))$.

Repeat with $l+1$. On common multiples the real exponential rates agree, so $\Lambda(z)=-\log R(z)/l$ is the same for both grids by analyticity. Every residue modulo $l$ contains infinitely many multiples of $l+1$. Comparing along them fixes the just-computed leading coefficient to $e^{r\Lambda(z)}$. This proves the asserted estimate uniformly in length.

## 3. Three attainable counts suffice

For $D_1$ leave sites $K,2K,3K,4K$ free, with all other sites called protected. Assign to every table address an interval in an equal-probability quantile subdivision of size $q=K+3+6(K+2)$. Use the bottom $K+1$ bands for positive numbers of protected ones, the more ones the lower. Entries with no protected ones lie above those bands. This enforces the end conditions and forces all interior protected sites to zero.

Discard the top band. Among the remaining unused $6(K+2)+1$ bands choose a narrowest $J_0$ of finite positive width $w$. In one direction there is room for $J_1,J_2,J_3$ at successive spacings of $K+2$ indices. Adjacent chosen bands have gaps at least $(K+1)w$. Every specified choice below has probability $q^{-l2^{K+1}}$ when all addresses are prescribed.

On the protected-zero slice use $J_0$ for all unspecified entries. Each consecutive pair of free sites shares exactly one table. In increasing order of bands, simple preference for zero on a pair uses $J_2$ for $00$, $J_1$ for mixed words and $J_0$ for $11$. In decreasing order exchange $J_0,J_2$. Agreement of strength $i$ uses $J_i$ on aligned pairs and $J_0$ on mixed ones in increasing order, and the reverse in decreasing order.

* Two simple outer pairs give one peak.
* An agreeing first pair of strength one and a simple last pair give two.
* Outer agreements of strengths one and three together with a bridge of strength two give three. In increasing order the bridge rewards only $11$ on the middle pair using $J_2$. In decreasing order it penalizes only $01$ using $J_2$.

The two outer bits force each pair to align. A single prescribed preference dominates the other $K$ background terms. When two preferences compete, the stronger gain exceeds the weaker by at least $(K+1)w-w=Kw$, since the two baseline entries can differ by $w$. This dominates the remaining $K-1$ terms. In the last construction precisely $0000,1100,1111$ survive.

Normalize the measures giving the coefficients $a_d(s)$ by multiplying by $R(s)^d$. They sum to one. For length $D$ in grid steps and reward $Y=\log V_D$ under this law, implicit differentiation gives

$$
 \Lambda'(s)=\frac{E^\circ Y}{lE^\circ D},\qquad
 \Lambda''(s)=\frac{E^\circ(Y-lD\Lambda'(s))^2}{lE^\circ D}>0 .
$$

Positivity already follows from two distinct counts at $D=1$. A quantitative consequence follows by considering the weight $[x^m]A/(1-A)$ of success at a specified grid point. Its ratio to $Z_{ml}(s)$ tends to $1/(R A_x)=1/E^\circ D$, hence this reciprocal is at least $c$. For $0\le s\le1$, with $b=2^{-l}q^{-l2^{K+1}}$, each of the rewards $0,\log2$ at $D=1$ has probability at least $b$. Thus $\Lambda''(s)\ge bc(\log 2)^2/(2l)$ and $I\ge bc(\log 2)^2/(16l)$. The bound is uniform in the atomless law at fixed $K$.

## 4. From Fourier decay to the two tails

For each $t\ne0$, the phases of $1,2^{it},3^{it}$ cannot all coincide. Thus $|a_1(s+it)|<a_1(s)$, with a uniform gap on compact frequency sets away from zero. The series bounds and circle argument then give exponential decay of $Z_N(s+it)/Z_N(s)$ on such sets. Near zero the analytic estimate and positive curvature bound its modulus by $C e^{-cNt^2}$. The rescaled centered characteristic functions converge to the Gaussian one.

For any continuous integrable $g$ with compact Fourier support, Fourier inversion and dominated convergence after rescaling imply, uniformly in $x$,

$$
\sqrt N E_s g(Y_N-x)=
\frac{e^{-(x-N\Lambda'(s))^2/(2N\Lambda''(s))}}{\sqrt{2\pi\Lambda''(s)}}\int g+o(1).
$$

This holds also for each fixed bounded interval indicator. To see this for $[0,h)$, smooth with $TJ(Tx)$, where $J$ is the normalized fourth power of $k(x)=\sin(x)/x$. The pointwise absolute error is at most $C[L(Tx)+L(T(x-h))]$, with $L(x)=k(x)^2+k(x-\pi/2)^2$. Indeed $J$ has cubic tail probability and $L(x)\ge c/(1+x^2)$. Both smooth bounding functions have compact Fourier support. Their integrals differ by $O(1/T)$. Take the limit in $N$ and then in $T$.

At $s=s_*$ write $T_N=Y_N-\log Z_N(1)$, with threshold $N\alpha+O(e^{-cN})$. For each $u>0$,

$$
\sqrt N E_{s_*}[e^{-uT_N}\mathbf1_{T_N\ge0}]\to\frac{1}{u\sqrt{2\pi v}} .
$$

Partition into half-open intervals of length $h$, sandwich the weights at interval endpoints and apply the local limit above. The scaled probabilities are bounded uniformly by a constant depending on $h$. A geometric majorant permits summation, then let $h$ decrease to zero. The same calculation applies to $-T_N>0$. The common change-of-measure factor is $Z_N(s_*)/Z_N(1)^{s_*}\sim e^{-NI}$. Take $u=s_*$ on the first half-line and $u=1-s_*$ on the second. This proves the two formulas.

## 5. A direct finite argument for every fixed neighborhood size

Here is a second proof of exponential separation that needs neither a local limit theorem nor a numerical calculation. Use the notation of the first section. Put $L=4K+1$, $b=\lfloor N/L\rfloor$, $R=L\,2^{K+1}$, $p=2/R!$ and $\rho=(1+\sqrt2)/\sqrt6$. Then

$$
 O_N=\mathbb E\min(1,M_N/\mathbb E M_N)
 \le [1-p(1-\rho^2)]^{b/2},
$$

$$
 \log\mathbb E M_N-\mathbb E\log M_N
 \ge b p \log(3/(2\sqrt2)).
$$

Split table starts into $b$ disjoint blocks of length $L$, ignoring any remainder. For one block relabel its starts $0,\ldots,4K$. Mark bits $2K,3K$ free and the other bits of $[K,4K]$ protected. Every table seeing a protected or free bit is in this block. A table seeing either free bit sees only free or protected bits. Exactly one table, with start $2K$, sees both free bits.

Fix two of the $R!$ equally likely strict orderings of all entries in this block. Give higher rank to entries containing fewer protected ones. This forces every protected bit to zero at a peak for either ordering. In the slice where all protected bits are zero there are $2K$ tables seeing exactly one free bit, each with a pair of entries. Place each pair in its own disjoint rank interval, the zero choice higher. Place these intervals between the lower two and upper two values of the shared table on this slice. All other ties in the prescription are resolved by the same deterministic ordering. The two full rankings differ only by exchanging labels $10$ and $11$ on the shared table. In descending order the four labels are

$$
 (00,10,11,01)\qquad\text{or}\qquad(00,11,10,01).
$$

If $v_1>v_2>v_3>v_4$ are the four values, the total singleton bias $a+d$ is smaller than $v_2-v_3$ by disjointness. The first ordering has a single peak on the two free bits. The second has exactly two. To see this, any drop from the upper two to the lower two dominates the sum of all single-bit biases, since the corresponding real intervals are disjoint and lie strictly inside this drop. The singleton biases all prefer zero. For the first order the word $10$ also improves toward $00$. For the second order both aligned words are stable. The remaining comparisons outside the protected region cannot see the free bits.

Call a block active if either ranking occurs. Reveal the sorted values in each block and the ranking except for the single hidden choice between the two complete permutations in each active block. Also reveal all unused tables. The number $H$ of active blocks has the binomial law with parameters $b,p$. Conditional on this information, the unseen choices are independent fair coins. Define $C$ by fixing the active intervals $[K,4K]$ to zero and counting solutions of the remaining exterior comparisons. These tests cannot see a free bit or the swapped entries. Maximization with those intervals fixed ensures $C>0$. Every active block contributes a factor of 1 or 2, so $M_N=C2^J$ for a revealed positive integer $C$ and $J$ conditionally binomial with parameters $H,1/2$. In particular $M_N$ is divisible by $2^J$ with $J$ marginally binomial with parameters $b,p/2$.

Denote the revealed information by $\mathcal F$. Then

$$
 \mathbb E[\sqrt{M_N}\mid\mathcal F]
 =\rho^H\sqrt{\mathbb E[M_N\mid\mathcal F]} .
$$

Cauchy–Schwarz and $\min(1,x)\le\sqrt{x}$ give the first bound. Conditional Jensen gaps add $H\log(3/(2\sqrt2))$, and the outer Jensen gap is nonnegative. This proves the second bound. If no block fits, both statements are trivial. The constants are deliberately small but independent of the table law.

## Scope and comparison

The argument uses a fixed positive interaction range and an atomless table law. At $K=0$ there is almost surely only one peak. Growing $K$, ties and arbitrary interaction graphs are outside the result. Tilting and local limits follow a standard strategy, see [Chaganty and Sethuraman](https://doi.org/10.1214/aop/1176989136) and [Chi](https://doi.org/10.1214/105051607000000023). The model-specific steps are the conditional insertion bound, the cyclic normalization for all lengths and the nonarithmetic support. This AI-assisted proof does not assert bibliographic priority or formal verification.
