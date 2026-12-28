# A current adjustment for the axial Eden time constant

On the undirected nearest-neighbor edges of $\mathbb Z^2$, use independent exponential times of mean one. Every traversal of a bond pays its original weight. Write $T(A,z)$ for the infimum of passage times along finite walks from a site of $A$ to $z$. The target is the almost sure limit $\mu=\lim_{n\to\infty}T(\{0\},(n,0))/n$. By the subadditive time-constant theorem ([Auffinger, Damron and Hanson, Thm. 2.1](https://arxiv.org/pdf/1511.03262#page=8)), this deterministic constant equals $\inf_{n\ge1}\mathbb E T(\{0\},(n,0))/n$. Integrability follows from the straight route.

The new claim is
$$
\mu\ \le\ \frac{10^{17}}{244709083731903178}
=\frac{50000000000000000}{122354541865951589}
<0.40864850.
$$
For the lower endpoint we use only the published bound $3/10$ of [Alm and Parviainen (2002)](https://doi.org/10.1017/S0963548302005266).

### Input and contribution

We use the retained-site approach of [s-d-h](https://github.com/s-d-h/axial-fpp-lean/releases/tag/v1.0.0), including the [eleven masks](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1184). The upper comparison developed through work by mrcoven94, lettuceclashroyale-dev, [Standrik with Codex](https://doi.org/10.83249/7p4k-9p26), 0thomas (board 18391), [tanaeem-moosa](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1277) and others. We start from the numerical data and four-row restriction in [justinehler, PR 1329](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1329), [pinned input](https://github.com/justinehler/left-to-solve-biology/tree/75ea7c39549b0372af198cb8bdf449c31b3b4198/evidence/eden-fpp-time-constant-z2/justinehler-2).

Anton Standrik directed this work with assistance from OpenAI Codex and OpenResearch for the search and checks. Codex also helped with the mathematics, implementation and writing. The original numerical input is from justinehler's `run.py` (SHA-256 `7c6fa5b3a4692ebd12126fa54a17f57d95f8826a61961d0ffd287a8e78ebc6a5`). We change all twelve current coefficients together. These increments are relative to the pinned input, whose speed numerator was $244709030338783178$.

| $k$ | Change to $B c_k$ | Change to $B w_k$ |
|---:|---:|---:|
| 1 | -678543270769 | 1033631834952 |
| 2 | -597025719377 | 1033631834952 |
| 3 | -1031102891772 | 1033631834952 |
| 4 | -948065034860 | 1033631834952 |
| 5 | 335266368900 | |
| 6 | -668669728912 | |
| 7 | 84769556253 | |
| 8 | 27192241245 | |

Here $B=10^{17}$. Weighting each change by $k$ adds $53393120000$ to the numerator. All contact signs must be verified with the changed coefficients. The proof below gives the reduction independently of earlier verification reports.

### U1. A static bound for the arrows

For a fixed target $z$ and positive cap $m$, let $H(A)=\mathbb E\min(m,T(A,z))$ for finite nonempty $A$. For any distinct directed nearest-neighbor arrows $p=(u,v)$ out of $A$, allow deterministic nonempty successors $A_p\subseteq A\cup\{v\}$. Then
$$
\sum_p[H(A)-H(A_p)]\le1. \tag{1}
$$

Condition on all weights except the bond $\{u,v\}$. Give that bond weight $m$ and denote the capped times from $A$ and $A\cup\{v\}$ by $b,c$. At weight $x$ the corresponding times are $\min(b,x+c)$ and $c$. A cheap path using the bond can be cut after its last crossing. Conversely the new source can be accessed for cost $x$. For $X\sim\mathrm{Exp}(1)$, $\mathbb E\min(X,b-c)=\Pr(X<b-c)$. Thus the expected drop on adjoining $v$ is the probability that closing the bond strictly raises the original capped time. Two such strict increases are disjoint. Take a path within less than both increases of the infimum and erase the prefix up to its last visit to $A$. Its suffix uses at most one bond leaving $A$. Opposite arrows on one bond with both endpoints in $A$ give zero drop. Summing and using $H(A_p)\ge H(A\cup\{v\})$ proves (1), including repeated destinations.

A record consists of $w$ consecutive nonempty rows spanning row zero. A row $r=(h_r,u)$ retains the columns $h_r-j$ for $j\in J_r$, including $0$ as a lag, and lags $1,\dots,4$ whose bit $j-1$ is clear in mask number $u$ of
$$
(8,9,10,11,12,13,14,15,0,4,6)
$$
with indices starting at zero. After initialization use each of the four arrows from each retained site, with multiplicity even when resulting records coincide. Insert the destination, discard sites more than four behind the resulting leader, and drop lag four if the new mask is missing from the list. A new end row is a singleton. These updates satisfy (1).

For connectivity only, complete each row with the ray $x\le h_r-4$. The rays supply no arrows or sources. Start from the origin with three successive single arrows westward from the left end, growing the segment $[-3,0]$ in row zero. Thereafter every retained site is connected to a ray inside the completion. Indeed the initial segment has this property. Every old completed site remains in the new completion, since a discarded site is covered by the new ray. The inserted site is adjacent to a previously retained site. This establishes the invariant also at births.

Write $\mathcal L f=\sum_p(f(s_p)-f(s))$ and $X=\max h_r$. Each step increases $X,w$ by zero or one. There are at most $20w$ arrows and $\mathcal Lw\le10$ by counting arrivals at the two ends. A leader $(X,j)$ has $|j|\le w$.

### U2. Signals and a potential

Each integer level carries a scalar and two auxiliary coordinates, indexed by $3t+c$. Put $A=10^{12}$, $D=10^{16}$, $e=(1,0,0)$ constant, $\Pi$ the scalar projection and $s_x(t)=e\,\mathbf1_{t\ge x}$. Set $\ell=(1,-1,0)$, $m'=(1,1,-2)$ and $\beta=(-4284,-1999999839013)/A$. Atom $a(x,i)$ is $s_x$ with auxiliary entries $\ell_i-\beta_1,m'_i-\beta_2$ at $x$. For scalar jump $j$ and auxiliary values $y,z$ at a level, the masses
$$
p_i=j/3+\ell_i(y+\beta_1j)/2+m'_i(z+\beta_2j)/6
$$
sum to $j$ and recover those values. With tails zero on the left and $e$ on the right, nonnegative masses give a finite probability mixture.

Use $G_r=K_rP$ with $(Pf)_c(t)=D^{-1}\sum_{b=-7}^7\sum_{j=0}^2 T_{cj}(b)f_j(t-b)$. The stencil has $T_{cj}(b)=T_{jc}(-b)$, with only scalar-to-scalar entries at the two extreme lags. Its scalar law is centered, nonnegative and of mass one, so $\Pi Pe=e$. Indeed $Pe=(1,1851194835248677/D,-488423505205811/D)$. In row coordinates $K_r$ uses the symmetric site matrix divided by $B$ on scalar levels $-3,\ldots,6$ and auxiliary levels $2,3$. It vanishes on the remaining coordinates through level 6 and acts as $\Pi$ above 6.

Check monotonicity of the scalar part of $Pa(0,i)$ through the 15 transition levels $-7,\ldots,7$. For each mask and marks $i=0,1,2$ check the recovered masses of $G_r a(h_r+p,i)$ on relative levels $-3,\ldots,7$ for $-10\le p\le14$. These are $27\,225$ mass tests. For $p\le-10$, $P a$ agrees with $Pe$ on every read of $K_r$. For $p\ge15$ it vanishes on the block. Below level $-3$ the output is zero. Above the checked band the jumps are scalar, so also check the three masses for $(j,y,z)=(1,0,0)$. This gives closure under $G_r$ from either the blank $e$ or any mixture.

For the chain $f=G_1\cdots G_w e$ use $F=\langle Pe,s_0-f\rangle$, summing componentwise products over all levels. The difference has finite support. A translated atom costs its threshold plus a mark-dependent constant. For $H_0=X+14$, the jumps at $t>H_0$ after any new row are the convolution of the previous jumps with the centered scalar law, since all inputs there and at the preceding level read only the scalar tail. The first row on the blank has no jumps above $X+7$. For $u=(x-H_0)_+$ and a centered shift $\xi$ in $[-7,7]$, $(x+\xi-H_0)_+^2\le(u+\xi)^2$. Thus the second moment above $H_0$ increases by at most 49 per row. Affinity and Cauchy–Schwarz give for every $\eta>0$
$$
F\le X+14+C_0+7\sqrt{w}\le X+C_\eta+\eta w/2,\qquad
C_\eta=14+C_0+49/(2\eta),
$$
where $C_0$ can be the sum of the absolute costs of the three atoms at zero.

### U3. Local contacts and cut currents

Form a message on either side of a cut by composing the row operators on $e$, with the nearest row acting last. If the messages outside row $r$ are $a,b$, insertion at column $x$ with $\Delta_r(x)=K_r-K_{r'}$ changes $F$ by $\langle Pa,\Delta_r(x)Pb\rangle$. Transpose the common prefix one row at a time, using symmetry on the finitely supported difference. Put
$$
H_r=\sum_{j\in J_r}\big(\Delta_r(h_r-j-1)+\Delta_r(h_r-j+1)\big),\qquad
D_{rt}=\sum_{j\in J_t}\Delta_r(h_t-j).
$$
Row $r$ receives the arrows from $t$ in $D_{rt}$.

All matrix supports below are relative to the appropriate row leader. Write $U_k f(x)=f(x+k)-f(x-k)$ and $S_k=\Pi U_k$. The axial and rim coefficients $c_k,w_k$ are the revised numerators divided by $B$. On auxiliary coordinates use $V=\sum(z/B)(A_{bij}-A_{-bji})$, where $A_{bij}f$ reads channel $j$ at $x+b$ into channel $i$ at $x$ and has all other outputs zero. The 33 entries run through $(i,j)=(1,1),(2,2)$ with $b=1,\ldots,8$ for each, then $(1,2)$ with $b=-8,\ldots,8$. Define
$$
J(a,b)=\sum_{k=1}^8 c_k\langle Pa,U_k b\rangle+
\sum_{k=1}^4 w_k\langle Pa,S_k Pb\rangle+\langle a,Vb\rangle.
$$
Every message has constant tails and finitely supported auxiliary coordinates. The shift differences and the auxiliary skew thus give finite sums. The current difference is
$$
\begin{aligned}
\nabla_rJ(a,b)&=J(a,G_r b)-J(G_r a,b)\\
&=\langle Pa,(N_r+B_r)Pb\rangle+
\langle a,VG_r b\rangle+\langle b,VG_r a\rangle,\\
N_r&=\sum_k c_k[U_k,K_r],\qquad
B_r=\sum_k w_k(S_kPK_r-K_rPS_k).
\end{aligned}
$$
Indeed $P$ commutes with translations, and $V$ is skew. Here $[U,K]=UK-KU$. Both $N_r$ and $B_r$ are symmetric as forms since $U_k$ and $S_k$ are skew. One can first transpose on finite inputs. Their output supports in row coordinates are contained in $[-11,14]$ and $[-14,17]$, respectively, by the shift ranges, the width of $P$ and cancellation where $K_r$ acts as $\Pi$. Testing against individual coordinates gives the same restrictions on input, validating symmetry on arbitrary messages.

Use the skew matrices $Y_r$ on convolved signals and $Z_r$ on raw signals. In units of $1/B$ the former uses the flux entries on scalar levels $-4,\ldots,8$ and auxiliary levels $0,\ldots,6$. The latter combines four times the raw flux with the scalar bin correction $\mathcal D^\top L_u\mathcal D$, where $\mathcal D f$ lists $f_0(-6)$ and differences $f_0(j)-f_0(j-1)$ for $j=-5,\ldots,9$. The bin matrix $L_u$ is skew. Equivalently use the resulting single skew on scalar levels $-6,\ldots,9$ and auxiliary levels $1,\ldots,6$. The coefficient of this combined matrix below is one. Each flux pair $(i,j)$ specifies the entry in row $i$, column $j$ and its negative in the transposed position.

$$
\begin{aligned}
E_r(a,b)&=2\langle Pa,H_rPb\rangle+4\langle Pa,Y_rPb\rangle
+\langle a,Z_rb\rangle-\nabla_rJ(a,b),\\
L_{rt}(a,b)&=E_r(a,G_t b)+4\langle Pa,D_{rt}P G_t b\rangle,\\
C_{rt}(a,b)&=L_{rt}(a,b)+L_{tr}(b,a).
\end{aligned}
$$
Here $a,b$ in $C_{rt}$ exclude both adjacent central rows. In the formula for $E_r$, subtract both auxiliary terms of $\nabla_rJ$. The two skew cross terms between $G_t b$ and $G_r a$ cancel. The remaining auxiliary contribution to $C_{rt}$ is
$$
-\langle a,VG_rG_t b\rangle-\langle b,VG_tG_r a\rangle.
$$

### U4. Exposed ends and total drift

At either end $t$ with inside message $b$, use a virtual singleton $r$ at $h_t-40$ and the contact $C_{rt}(e,b)$. Since $PG_t b$ vanishes below $h_t-10$, $K_r$ on this signal equals $\Pi$. The low row contributes only arrivals from $t$, each replacing it with a singleton $n_j$ at $h_t-j$. The high row sees the blank on all needed reads. In particular its auxiliary term $-\langle b,VG_t e\rangle$ remains. Hence
$$
C_{rt}(e,b)=E_t(b,e)+4\sum_{j\in J_t}\langle Pe,(\Pi-K_{n_j})P G_t b\rangle.
$$
Each summand is the birth increment. At the front of the product use $F(\Pi P f)=F(f)$ for a nonempty chain, by centering on $s_0$ and transposition on $s_0-f$ with $\Pi Pe=e$. At the back, $G_tG_r e=G_t e$ by separation, so comparing the virtual and actual singleton tails gives the same formula by transposition. This also handles a one-row record. A sign diagnostic is to move east from the leader of the four-site segment and then north at the new leader. The rows $t=(1,8)$ and $s=(1,7)$ give $\langle G_s e,V G_t e\rangle>0$ in the end formula before the minus sign. Its value times $10^{83}$ is `560955419777465279298514717583907267818348618847369485903870623992644045958536`.

**Total drift.** Sum all internal and both end contacts. For each row the two orientations cancel the skew matrices and subtract twice the same symmetric current difference. The differences telescope from $J(e,f)=2v$ to $J(f,e)=0$, since each scalar step difference sums to $2k$ and the auxiliary differences sum to zero. Horizontal increments occur twice with weight two, vertical increments once with weight four. Thus
$$
\sum C=4(\mathcal LF-v),\qquad
v=\sum_{k=1}^8 k c_k+\sum_{k=1}^4 k w_k
=\frac{244709083731903178}{10^{17}}. \tag{2}
$$
It suffices that all contacts be nonnegative. For the three preliminary states before the four-site segment assign prices $F_*-3v,F_*-2v,F_*-v$, where $F_*$ is that segment's price. They have drift $v$ and still satisfy the growth bound.

### U5. Limiting the range of a contact

Assume $h_r\le h_t$ by swapping the two orientations. For a gap at least 19 the contact is independent of the lower row at fixed absolute exterior signals. Indeed $K_t P K_r=K_t P\Pi$ since the lowest read is $h_t-10>h_r+6$, and $G_rG_t b=\Pi PG_t b$. The low horizontal and skew terms vanish by separation, since the convolved reads end by $h_r+8$ and raw reads by $h_r+9$. The high horizontal and skew terms see $K_r$ only above its block. No low arrival affects $t$. Every arrival from $t$ to $r$ makes a singleton at the arrival column, and the old term there uses $K_t P K_r$ after transposition.

For the commutators combine the two orientations first. With $Q=K_t P K_r$ and $B_{rk}=S_k P K_r-K_r P S_k$, the operators between $Pb$ and $Pa$ reduce by expansion to
$$
\begin{aligned}
K_tP[U_k,K_r]+[U_k,K_t]P K_r&=[U_k,Q],\\
K_tP B_{rk}+B_{tk}P K_r&=S_kP Q-QP S_k.
\end{aligned}
$$
The remaining auxiliary term is $-\langle b,V G_t\Pi Pa\rangle$ because $V\Pi=0$. This proves the asserted independence. For gaps above 20 move the lower row up to gap 20 and use **mask index zero** there. Its completion is dense through its new leader. In particular this applies to the virtual end.

Translate the two leaders to $0,d$. Require $0\le d\le20$ and at equality of leaders order the two mask indices increasingly, allowing equality. There are $66+20\cdot121=2486$ triples. Write $h$ for either central leader, $H$ for the greater one, and $\delta=H-h$. The contact uses the adjacent exterior signal $a$ only through $a$ on $[h-14,H+17]$ and $Pa$ on $[h-14,H+24]$. Indeed the row-difference matrices extend at most to the new leader plus six, the commutators have the stated windows and $VK_r$ uses auxiliary output levels 2 and 3 with shifts at most eight. In the opposite orientation, reading $PG_r a$ through $H+17$ requires $G_r a$ through $H+24$, with $K_r$ zero below its block. Thus raw data on $[h-21,H+31]$ suffice. Atom thresholds at or below $h-21$ are equivalent to the blank on these reads, including equality by the extreme tap restriction. Thresholds above $H+31$ contribute zero.

### U5a. Admissibility before averaging

Consider the two central rows and one immediate exterior row on each side. A forbidden configuration is a nonempty choice of sites among lags $0,1,2$ of these rows satisfying the following closure rules.

* Each selected site must be retained. Every retained horizontal neighbor must be selected too. In particular one cannot step onto lag 3, which has a neighbor on a ray.
* Across every internal row link in both directions, a selected lag $k$ looks at lag $k+h'-h$ on the neighboring row of leader $h'$. A lag at least four reaches a ray and rules out closure. At a smaller retained lag the neighbor must be selected.
* On each exterior row, every selected site must also satisfy the outward test below. This guarantees that no further row supplies a neighbor.

An absent row has empty selection. A negative neighboring lag lies above that row's leader and gives no edge. A closed nonempty choice contradicts the path to a ray. Raising a row and making its completion dense preserves this exclusion. A closed selection on the dense row must be empty and all former neighbors in that row remain available. This explains why the gap reduction, including the addition of a dense representative outside an exposed end, needs no reachability assumption on the replaced record.

For a central row of leader $h$, let $s$ be its immediate exterior row and $q$ the row beyond that. Expand the message from $q$ into atoms at absolute level $x$, writing $p=x-h_s$. Its support gives $h_q\le x+3$. Thus $-k>p+3$ suffices to avoid any neighbor in $q$. If $x\ge h_q+2$, even $-k>p-2$ suffices. Below $h_q+2$ the jump is purely scalar because $K_q$ has no auxiliary output there. Retain this jump intact whenever a terminal occupied lag $k\in\{0,1,2\}$ of $s$ has $k+1$ absent and
$$
p-2<-k\le p+3 .
$$
These are 47 special mask-threshold pairs with $-5\le p\le1$. Use the gate $-k>p+3$ for the scalar label, and $-k>p-2$ for ordinary labels. For a nonspecial pair any closed selection passing the latter gate also passes the former. Otherwise its largest selected exterior lag witnesses the displayed condition. Splitting a special pure scalar input into ordinary marks *before* the test could exclude a required contact. After testing one may evaluate its law by the convex masses for $(1,0,0)$ in U2.

As a check, from the four-site segment take three upward steps at column $-3$, then one upward step at column zero from row zero. The word is $(0,0),(0,3),(-3,7),(-3,7)$. At the last pair the input to $(0,3)$ has a positive scalar jump at $x=-2$. With the other exterior blank the scalar label passes the filter, whereas all three ordinary labels fail.

Apply $G_s$ to each resulting input. Use the following finite representatives.

* If $q$ is absent or $p\le-10$, keep $s$ and use threshold $-10$, mark zero. On the reads of $K_s$ the convolved input agrees with $Pe$, and in the low-threshold case $h_q\le h_s-7$ whenever $q$ exists.
* If $p\ge15$, retain $x,i$ and put the dense index-zero row at $x-15$. Both versions give $\Pi Pa(x,i)$ and the leader can only increase.
* After these replacements set $z=h_s-h$. For $z>34+\delta$ the lower support is above $H+31$, giving zero. For $z<-43$ the output is blank throughout the read window since its last possible jump is at $h_s+22$. In that case or if $s$ is absent, use a dense row at $h-43$ with threshold $-10$ and mark zero.

This gives 828 ordinary laws, from 25 thresholds $-10,\ldots,14$ with 11 masks and three marks, plus three at threshold 15 with index zero. Appending the 47 special labels gives 875 laws. One can also free slots for them by identifying the three marks at threshold $-10$ for each mask, and using mask index zero at threshold 14 for each mark. At 14 the block already sees zero and making the row dense preserves admissibility. The filter uses only masks, leaders and gates. If the test is implemented by connected components, an exit is a ray, lag 3 or failure of the outward gate. A nonempty closed choice exists exactly when some component has no exit. Only central lags are needed to join the two sides once all component exits on each side are recorded.

### U6. The finite obligation for `run.py`

Check the insertion and support rules, stencil and block symmetries, scalar normalization and centering, mass inequalities, skew forms and exact speed above. In each triple, evaluate the bilinear contact of U3 on ordinary exterior atoms relative to the corresponding central leader. Use levels $-21,\ldots,31+\delta$ and three marks in level-major order. With positive scale $B^3 A^2D^4=10^{139}$ the resulting matrix $C^d$ has integer entries and dimensions $(159+3d)\times159$.

For each exterior law at slide $s=z+43$ with $0\le s<78+\delta$, the 78 output masses on relative levels $-3,\ldots,22$ scale to integers of sum $M=6BA^2D$. Form $R_\delta$ by adding mass $k$ (zero-based) to index $\max(0,3s+k-75)$. Discard indices $\ge159+3\delta$ with no renormalization. This is exactly the window reduction of U5. The numerical obligation for every pair passing U5a is
$$
                 R_d^\top C^d R_0\ \ge\ 0 . \tag{3}
$$
The left side is $10^{139}M^2$ times the coded contact. A certified nonnegative lower enclosure suffices. Any reduction of this test must cover every allowed pair and justify all arithmetic error bounds. Apply the filter in the original physical coordinates, before any arithmetic alignment of different gaps. By construction every pair left by expanding the two exterior messages passes this filter. Bilinearity and nonnegative mixing weights transfer (3) to each actual contact, including the ends. Equation (2) now gives $\mathcal L F\ge v$.

### U7. From drift to the prescribed axial point

Work on the three preliminary states and all records satisfying the ray invariant. This domain is closed under every permitted arrow. Fix an integer $n\ge1$, $0<\eta<v/11$, $q=v-11\eta$ and an integer $N\ge1$ with $qn\le\eta N/2$. Use a bounded function $H$ satisfying (1) and $H\le z+n-X$ on $0\le X\le n,\ w\le N$. On this region $\Phi=F-\eta w+qH$ is bounded above. Any value above $n+C_\eta+qz$ implies $\eta w/2<(q-1)(n-X)\le qn$, hence $X<n,w<N$. Every successor would be in the region and $\mathcal L\Phi\ge v-10\eta-q=\eta$. If the supremum exceeded the threshold, a state above it within $\eta/(20N)$ of that supremum would contradict the arrow count. At the origin seed this yields
$$
H(\mathrm{seed})\le z+\Lambda_n,\qquad
\Lambda_n=\frac{n+C_\eta+\eta-F(\mathrm{seed})}{q}.
$$

Write $h_m(u,y)=\mathbb E\min(m,T(\{u\},y))$. Use the average of the capped means for placements $(x,j)\mapsto(a+x,b\pm j)$ of the same record, with target $y$. Both placements preserve (1), hence so does their average. The seed placements agree. From a leader $(X,j)$ a horizontal walk of mean cost $n-X$ reaches column $a+n$. The triangle inequality with capped continuation bounds $H$ by $n-X$ plus the average of $h_m((a+n,b\pm j),y)$. The leader is fixed by the record, so this uses no independence between this walk and the continuation.

For $\rho>0$ put $Q_k(b)=(b^2+kN^2+\rho^2)/(2\rho)$. We have $Q_0(b)\ge|b|$ and the average of $Q_k(b\pm j)$ is at most $Q_{k+1}(b)$ for $|j|\le N$. The vertical route starts an induction for every $a,b\in\mathbb Z$ giving
$$
h_m((a,b),(a+kn,0))\le k\Lambda_n+Q_k(b).
$$
Indeed for the next step set $y=(a+(k+1)n,0)$ and use the preceding estimate at the two shifted starting points with $z=k\Lambda_n+Q_{k+1}(b)$. At $a=b=0$ take $k=\rho=N^2$, so $Q_k(0)=k$. Removing the cap by monotone convergence gives $\mu n\le\Lambda_n+1$. Letting $n\to\infty$ at fixed $\eta$, then $\eta\downarrow0$, gives $\mu\le1/v$.

## How to audit the computation

Run `python -I run.py` with NumPy, with assertions enabled. No files or network access are needed. The last line gives the interval with rational string endpoints. The verifier recomputes (3) with outward error bounds. The lower endpoint is the literature value given above. This submission uses the certified-computation route.

### Tables, operators and coverage

The compressed literal in `run.py` is an integer JSON table. The digest checks its identity. No signs, search tree, matrix products or results of an earlier run are taken on trust. The input uses the numerical parameters of the cited PR with the raw skew terms folded into a single matrix as in U3. The twelve changes are applied once, before constructing any operators. The `shifts` and `rim_pp` arrays implement $c$ and $w$ respectively. The `RAW_SPECS` entries are ordered $(b,i,j)$.

* To interpret the indexing, `W` is $B$ times the difference between $K$ and the scalar projection on levels at or above the leader. The latter is added separately in `G`. The flux array uses upper triangular pairs in index order, omitting pairs of two scalar levels both above 4. The combined raw array uses all upper triangular pairs on its support.
* `movement` accumulates the twice-weighted horizontal and fourfold vertical increments with the multiplicity of each destination. The diagonal loop accounts for moving the scalar half-line. `comm` and `rimpp` give the **negatives** of the two scaled commutators. In the second, the half-line term of $KPS_k$ plus its transpose cancels except across the cut. `auxrim` uses $K V$, whose transpose is $-V K$.
* `side` and `terms` form the integer operators. In `oriented` the four bilinear terms use signal pairs $(Pa,PG_t b)$, $(a,PG_t b)$, $(a,G_t b)$ and $(Pa,G_t b)$ respectively. The integer signal multipliers are $AD$ for $Pa$, $A$ for $a$, $BAD$ for $G_t b$ and $BAD^2$ for $PG_t b$. The corresponding matrix multipliers are $B^2D,B^2D^2,B^2D^3,B^2D^2$. Each product therefore has the scale in U6. The other orientation interchanges masks and reverses the signed gap. Transposing its answer aligns the indices.
* `rows` and `cross` enumerate precisely the horizontal and two directional tests in U5a. Differences of leaders saturate at $\pm4$, since a lag on one side then meets a ray or lies above the other leader. The outward test takes the form $-k>x+3$, with $x=p$ for special labels and $x=p-5$ otherwise. Clipping $x$ to $[-6,-3]$ preserves its truth for $0\le k\le2$. A side permitting a nonempty exterior selection with empty central selection is blocked, encoded by signature zero. Every other signature records all possible central selections as bits. `unlinked` looks for a compatible nonempty choice across the two central rows. `rect` groups left signatures by their identical sets of admissible right signatures. This is a disjoint partition, independent of any signs.
* The resulting 2,486 triples have 74,969,136 matrix entries in total. There are 2,601 rectangles containing 4,341,662,341,564 admissible pairs of slide and law codes. These counts are checked. They refer to the 875-code convention, including repetitions.

### Lower enclosures

Use IEEE binary64, round to nearest, and ordinary matrix products as scalar dot products. Summation trees may vary and fused multiply-adds are allowed. The argument requires full precision for products and accumulations and excludes transformations that mix distinct dot products. All sparse matrix assembly, including additions with cancellation, uses exact Python integers. Conversion starts only after this step.

Write $u=2^{-53}$ and $\gamma_k=ku/(1-ku)$. A product of at most $k$ rounding factors differs from one by at most $\gamma_k$. For an entry $z$ of $C^d$ expand the two orientations above into scalar monomials, using the **already combined exact integer** matrix entries. Let $T$ be the sum of absolute magnitudes of those monomials. The second evaluation in `oriented` uses absolute operands throughout, including the cached products. Each monomial passes through three conversions, at most two inner products of length at most 123, and the intervening and final sums. Even charging twice the inner length in each dot product takes fewer than 600 rounding factors per path. Thus
$$
|\widehat z-z|\le\gamma_{600} T,\qquad
(1-\gamma_{600})T\le\widehat T\le(1+\gamma_{600})T.
$$
For $e=2^{-42}$ the program forms $z_-=\operatorname{fl}(\widehat z-e\widehat T)$. Binary scaling is exact. The bound
$$
z_--z\le
[\gamma_{600}+u(1+\gamma_{600})-e(1-u)(1-\gamma_{600})]T\le0
$$
follows by using the absolute rounding error in the final subtraction.

Each of the two exterior averages has nonnegative integer weights. Of the 26 triples of weights, 24 factor into an integer scalar times one common vector of sum $6A$. `factors` checks all these factorizations in integers, retaining the six weights of triples 5 and 6 individually (zero-based). This leaves 30 terms. `windows` pads the left with copies of coordinate zero, the right with zeros, in agreement with U6.

Before each averaging stage replace each input $x$ by $\operatorname{fl}(x-a|x|)$ with $a=2^{-44}$. This map is monotone and so commutes with minima. The preliminary three-term sums, length-30 dot products, conversions and replacement rounding cost fewer than 160 factors per path. For the resulting lower estimate $Y$ we have
$$
Y-\sum_i w_i x_i\le [\gamma_{160}(1+a)-a]\sum_i w_i|x_i|\le0.
$$
This also applies to signed inputs. Scaling a rounded final dot product alone would provide no such guarantee in the presence of cancellation.

For range control the converted input magnitudes are below $L=2^{307}$, checked using the tighter decimal limit $10^{92}$. The initial absolute expansion is bounded by $8\cdot123^2 L^3<2^{940}$, also bounding the intermediate unrounded sums with operands bounded by $L$. This leaves ample room for the rounding factors. The program checks $\widehat T<10^{148}$, so $|z_-|<2\cdot10^{148}$. Each outer law has mass at most $M=6\cdot10^{57}$ after clipping, with preliminary three-term weights of sum $6\cdot10^{12}$. Including rounding, all subsequent contractions are below $4\cdot10^{148}M^2<10^{265}$ in magnitude. The initial rounded integer operations stay on the integer grid. The successive exact scalings refine that grid at most to $2^{-42},2^{-86},2^{-130}$. A further halving in a split heuristic is harmless. Every nonzero value on these grids is normal.

### Why a group test certifies every member

Within a rectangle, a nonnegative entrywise lower matrix is sufficient. Otherwise, after the first downward adjustment, ignore columns without negative entries. Every remaining column dominates their coordinatewise minimum. A nonnegative lower projection of that minimum by a left law certifies the law against all right laws. `suspects` applies this test in either orientation. Choosing the orientation with the shorter unresolved list changes only the work.

`projected` computes the remaining individual first projections. Rows already nonnegative are done. After the second downward adjustment, a group's coordinatewise minimum is a lower vector for every member. `worst_bounds` tests this vector against all allowed opposite laws, skipping only slides with no negative input and replacing forbidden answers by zero. Nonnegative minima discharge the group. Otherwise it is split into two nonempty disjoint subsets. A negative lower estimate on a singleton aborts the run. No choice of split can certify a sign. The program checks that every unresolved row has been covered before it emits the bound.
