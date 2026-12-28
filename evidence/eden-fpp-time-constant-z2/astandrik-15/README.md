# Three separate payments and a directional envelope for exponential FPP

Verification package by Anton Standrik with OpenAI Codex. The claim is the **lower** bound
\[
      \mu(e_1) \ge 40169170901641/10^{14}.
\]
Here the weights on undirected nearest-neighbour edges of the square lattice are independent exponentials of mean one. The right endpoint 503/1000 in `claim.json` is the published upper bound quoted in the [problem](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2). This calculation does not use a conjectural upper estimate. Run `python3.12 -I run.py` in the offline biology container with assertions enabled.

## Provenance and scope

The starting point is [mocca95, candidate 21554](https://github.com/mocca95/left-to-solve-biology/tree/4deb054ed704114944e0cb2700e8db3b7fef70f5/evidence/eden-fpp-time-constant-z2/mocca95-1). Its original `run.py` has SHA-256 `17ac41a212d2da6c129bcba4c669136f6a660dc34572e56f85e377fa53070b66`. The original header is retained below an attribution line. This program uses the same raw matrices, positive insertion laws, complementary prices and signed correction. The earlier [Alex-Bouchet contribution](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1361) builds on [justinehler's four-mask comparison](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1339), [PR 1312](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1312) and the [signed method of tanaeem-moosa](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1277).

Our changes keep the three terms on each side separate through projection, charge each at its own relative height, and strengthen the lower estimate on a payment using two different height profiles. Every affected inequality is rechecked. The scalar readout uses a new block length, local allowance and exponential tilt. The proof below gives the changes to the cited comparison explicitly. The numerical program checks the finite inequalities. The comparison with the original process and the analytic passage to the limit require mathematical review. No external calculation or prior verdict is an input to the program.

For comparison, [leoderuelle, PR 1423](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1423) reports a lower endpoint of 0.40169096704265. The gain over that claim is exactly 0.00000074197376. This program starts from candidate 21554 and rechecks its own modified inequalities.

## Which finite estimate suffices

Use the fixed exterior construction of [Alex-Bouchet, Sections 1–5](https://github.com/Alex-Bouchet/left-to-solve-biology/blob/ca6036ab25c16befae608b499a837b18dba25d75/evidence/eden-fpp-time-constant-z2/Alex-Bouchet-1/README.md) and [mocca95, Section 1](https://github.com/mocca95/left-to-solve-biology/blob/4deb054ed704114944e0cb2700e8db3b7fef70f5/evidence/eden-fpp-time-constant-z2/mocca95-1/README.md). For half-height T, work on the induced rectangle with horizontal range \([-20T,3T]\) and vertical range \([-T,T]\). Start at the union of the left boundary and all sites with \(x\le0,\ |y|\le w\). Write \(D(T,w,l)\) for the mean minimum time to column l.

Each row retains a leader and can omit either, both or neither of the two sites immediately behind it. A hole is filled for free when both neighbouring leaders reach its column. A fixed dense exterior row 100 columns behind the left boundary is used at either end. These two rows have no clocks. All physical bonds contributing to the same new site keep their multiplicities. Every accelerated update contains the old set and the arrival site. The inward row maps are denoted by G. The symmetric join of the inward messages plus two has the same expected value F at every cut. The row and cut identities imply
\[
   4{\cal L}F\le4v+\sum C,\qquad v=2.4894128957522236,
\]
where C is the signed contact of two adjacent rows. There are \(n=2T+2\) contacts including both artificial ends. The current differences telescope, the oriented skews cancel, and the two outside rows contribute blank-equivalent messages with no outside horizontal term. Adding their formal incoming jumps only increases the drift.

The sum of all directed nonnegative payments on this extended word is at most
\[
    (1+2(n+1)\beta)/(1-\delta),
 \quad \beta=61/10^{26},\quad\delta=47060/10^9 .
\]
This is the unchanged signed propagation bound. Complementary prices telescope to one before the signed correction. The lag estimate pays each outstanding correction by a previous payment and 55 future ones, with a terminal error at most \(\beta\) per row per orientation. Summing in both directions costs the fraction \(\delta\) of the total, which is moved to the left. The original allowance for a gap beyond 16 is \(1+\xi\), where \(\xi=156657/10^{11}\). Crucially, `check_prices` uses the original gains for these two arguments. The lowered gains introduced below are used only for the normalized finite comparisons.

Let S be the sum of the six payments incident to the cut. Our signed tests show \(C\le\varepsilon+\lambda S\) after normalization, with
\[
 A=2^{80},\quad K=2^{60},\quad
 \varepsilon=6/A,\qquad\lambda=7778/10^8.
\]
The gap reduction compares the original sum S with the normalized one and requires the factor \(1+\xi\) only once. Because each payment occurs in at most three contacts, a bound on the drift is
\[
 v_* = v+\tfrac14\left(n\varepsilon+
 3\lambda(1+\xi)(1+2(n+1)\beta)/(1-\delta)\right).
\]
Stopping at the first hit gives \(F\ge l\). At the start the recessed rows are blank-equivalent and
\[
 F\le B(w)=11+\left\lceil\sqrt{(4w+1)\sigma^2/3.1415926535897}\right\rceil .
\]
Here \(\sigma^2\) is the variance of the centered scalar convolution step. We use [PR 1277, lower Section 6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1277) for the absolute first moment estimate. The program checks the flat convolution, variance and a lower bound on \(\pi\) from Machin's identity. The drift inequality and the stop bound give \(D(T,w,l)\ge(l-B(w))/v_*\) by backward induction on the unoccupied sites. At each step a boundary bond is uniform and the mean holding time is the reciprocal of the number of boundary bonds. Enlargement at a hit can only reduce the remaining mean.

## A directional lower envelope

Let \(r=193/200\), \(d(x)=r^{|x|}\) and \(H(x)=d(x)m(x)\). The new multiplier is one at zero. The following table defines the rest of m in thousandths, with its last value repeated.

| distance k | 1 | 2 | 3 | 4 or more |
|---|---:|---:|---:|---:|
| \(1000m(-k)\) | 1036 | 1064 | 1073 | 1073 |
| \(1000m(k)\) | 1017 | 1026 | 1031 | 1034 |

The inequalities \(0<H\le1\) and \(H(x)d(y)\le H(x-y)\) hold on all integers. For the second, opposite signs of x and y allow monotonicity of m on the relevant half-axis. For equal nonzero signs use \(|x-y|+2\le|x|+|y|\) and \(r^2\max m\le1\). The two cases involving zero follow directly. The cap at one follows from the checks at distance one and \(r^2\max m\le1\) thereafter.

Denote the true signed-corrected payment of row i at atoms a and b by \(w_i(a,b)\). With row leader zero, for each of the four row types and each of 26 incoming levels y and four marks t, `check_prices` computes a nonnegative reduced gain \(p_i(y,t)\) such that
\[
    H(x)p_i(y,t)\le w_i((x,s),(y,t))
        \qquad(-50\le x\le50,\quad s=0,1,2,3).
\]
Indeed `numer` is the integer numerator of the post-insertion price minus the pre-insertion price including the original signed correction. The scale `denom` incorporates \(r^{|x|}/K\). Thus `numer/denom` bounds the gain in units of \(1/K\) before division by m. The code takes downward integer quotients, then the minimum over all probes and the old gain. It checks the multiplied inequality for every probe and uses the resulting 416 values directly. The gain hash is only a consistency test.

On the east tail the two prices scale by r at the next site. On the west tail they both transform by \(z\mapsto1-r+rz\). Their difference and the signed adjustment therefore scale by r on both tails. Since m is constant there, the endpoint checks extend. For \(y<-12\) the insertion law is unchanged and monotonicity gives the comparison at level −12. At \(y\ge13\) the reduced gain is zero, covered by nonnegativity of the original payment. Restoring an arbitrary row leader \(h_i\) translates both arguments, giving
\[
 w_i(a,b)\ge H(a_x-h_i)p_i(b)\ge H(a_x)d(h_i)p_i(b).
\]
The new \(p_i\) is evaluated at the level of b relative to \(h_i\). A blank at a physical end is handled by the original exterior substitution before these tests.

## Keeping the six terms separate

Order the four rows as \(l,i,j,r\). For fixed incoming atoms a and b sample
\[
  Y\sim G_l(a),\quad Z\sim G_i(Y),\qquad
  X\sim G_r(b),\quad U\sim G_j(X)
\]
with the left and right samples independent. The oriented part of S at i is
\[
  \mathbb E[w_i(a,U)+w_l(U,a)+w_i(X,Y)].
\]

**Order of substitutions.** Normalize the full sum S before applying separate lower bounds to the six products. In the absence of the signed corrections, complementarity cancels the intermediate prices, leaving
\[
 S_0=\mathbb E[P(a,G_i U)+P(b,G_j Z)]-1 .
\]
Here the price against an insertion denotes its expectation. The two prices P and Q are the complementary prices before taking the signed difference, with \(w_i(a,u)=P(a,G_i u)-Q(a,u)+d(a_x-h_i)c(u_x-h_i)\). Suppose \(x=a_x<h_l-12\) and replace x by \(x'=h_l-12\), preserving its mark. The insertion Y and the contact stay fixed. The outer correction is zero at both inputs. Only the correction in \(w_i(a,U)\) can change. If it is active, \(6\le U_x-h_i\le12\), the output of \(G_i U\) lies between \(h_i-2\) and \(h_i+21\) and the shift in P is at most 27 in absolute value. Write \(D=\max(d(x-h_i),d(x'-h_i))\). From the endpoint with the larger decay, the first or last unit step decreases the uncorrected price by at least
\[
 (1-r)r^{48}D/2>5\cdot10^{-8}D
\]
by the geometric price formula. Count that step only once. All other steps have the correct sign. The right-hand side dominates the change in the correction. If the correction is inactive, use monotonicity of P alone. Thus the true sum cannot increase, also after reflection. For an input at least 13 above its row, keep x fixed and replace the row by a full row at \(x-13\). This preserves the free insertion and the outer correction remains zero. A blank input is obtained by taking its height to minus infinity at a fixed row. An absent exterior is obtained as a limit of full rows with coincident input and leader receding to minus infinity. The exterior's own payment then tends to zero.

Apply the central gap comparison and the exterior height bounds to S with its original corrections. Only at the resulting representative use the following products. At a nonzero contact the chain of comparisons is
\[
 C_{\rm old}\le C_{\rm table}\le\varepsilon+\lambda (P_L\cdot H_R+P_R\cdot H_L)
 \le\varepsilon+\lambda S_{\rm table}\le\varepsilon+\lambda(1+\xi) S_{\rm old}.
\]
This argument requires no monotonicity of the individual products when x changes.

Define the left price and height vectors by
\[
 P_L=(d(h_l)p_l(a),\ \mathbb E p_i(Y),\ \mathbb E p_j(Z)),\qquad
 H_L=(\mathbb E H(Z_x),\ \mathbb E H(Y_x-h_j),\ H(a_x-h_i)).
\]
Define \(P_R,H_R\) by reflection of the row order and interchange of a,b. Notice that the middle height is measured from the **other** central leader. Apply the translated inequality to the first and third oriented terms and the separated inequality to the second. After adding the reverse orientation, independence gives
\[
            P_L\cdot H_R + P_R\cdot H_L \le S.
\]
This is why `contributions` pairs the outer gain with two insertions, the middle gain with one, and the inner gain with the original input. Each factor is nonnegative. Omitted probability mass, reduced gains, multiplication by \(\lambda\), and divisions of the two successive projections are all rounded down on the payment side.

Each height entry is in units of \(1/K\). Price entries are in units of \(1/K\) with multiplier \(2^{13}\lambda\), rounded down. The cross product, after multiplying its right factors by 128 and dividing by K, consequently gives a lower bound in the same units as \(A\lambda S\) since \(2^{13}128 K=A\). Both right arrays are rescaled. This use of 128 is exact. It is independent of the sign of the raw contact.

## Exhaustion and arithmetic

All support tests from candidate 21554 remain in force. The normalized leaders are −d and zero. The 254 raw matrices give 13 rectangles at equal height, 240 at heights 1 through 15, and four at height 16. The equal-height count includes both donor choices when required. `solve` compares the complete ordered keys with `RECTS`, including the orientation. The bank contains 416 input laws in a 24-level window of four marks each. The external level ranges from −54 to 53 relative to the upper central leader. The code restores any lost probability in a 97th column multiplied by the maximum of the 96 signed entries, including negative maxima. This gives an upper estimate of a signed dot product. For the new nonnegative payments, `slide_apply` splits each factor into three base-\(2^{20}\) digits, allowing the high digit to equal \(2^{20}\). The 96-term products are bounded by \(96\cdot2^{40}<2^{47}\). Each digit sum is integral in binary64, and the carries implement floor division by K. A separate integer calculation checks selected endpoints and interior probes.

For the matrix construction and directed floating screens we use the error estimates of [candidate 21554, Section 2](https://github.com/mocca95/left-to-solve-biology/blob/4deb054ed704114944e0cb2700e8db3b7fef70f5/evidence/eden-fpp-time-constant-z2/mocca95-1/README.md). The raw construction retains its 256- and 75-bit truncations, upward rounding of the signed halves and the per-matrix bound on lost units. Only the comparison threshold in the final projected expression has decreased from 12 to 6. This threshold is applied after all directed roundings. The total upward error on a raw entry may exceed six grid units. A group is tested with the largest contact and smallest nonnegative credits on its right side. Undecided groups split. In the last comparison the two directions have three products apiece. The exact fallback uses \(97+6=103\le105\) slots. Even the sum of the absolute digit products is below \(3\cdot105(2^{20}+1)^2<2^{49}\). The screens use binary32 and binary64 dot products of at most 97 entries. The margins \(1.2\cdot10^{-5}\) and \(4.5\cdot10^{-14}\) cover the standard \(\gamma_{97}\) bounds and the conversions. The short positive credit sums involve at most six products. Their relative error is smaller than the downward factors. The checks presume ordinary IEEE arithmetic without reduced precision matrix multiplication, as in the pinned CPU container. They are not a claim that the whole program uses integers alone.

## Readout

Use the six-bin crossing argument of [candidate 21554, Sections 3–4](https://github.com/mocca95/left-to-solve-biology/blob/4deb054ed704114944e0cb2700e8db3b7fef70f5/evidence/eden-fpp-time-constant-z2/mocca95-1/README.md). For an edge on a unit square, the detour along the other three bonds has a gamma sum with shape three. The entropy comparison there gives
\[
 -\log\mathbb E e^{-sD_{\rm random}}\ \ge\ q(s)\mathbb E D_{\rm random},
 \qquad q(s)=s/(1+\alpha s/2).
\]
The estimate uses \( (254/297)(1+t)^2\le\alpha\) for every \(0\le t\le s\). The right endpoint is the worst by monotonicity. We restrict the check to this interval and use \(\alpha=855219/10^6\).

Take \(R=2544000000000000,\ T=6R,\ s=1/34919967,\ a=46/s,\ X=5R-a,\ Y=5R\). For horizontal exits take \(w=R\) and distance X. For vertical exits take \(w=R+a\) and distance Y. The two initial bounds are 75370390 and 75370414. With \(c=1.79175948,\ b=18,\ L=40169170901641/10^{14},\ \theta=sL\), the exact scalar tests are
\[
 \begin{aligned}
 q(s)(X-B(R))/v_* &\ge\theta X+c,\\
 q(s)(Y-B(R+a))/v_* &\ge\theta X+c+b,\\
 \theta(X-3R)&\ge40,\qquad e^c>6+2e^{-b}+16e^{-40}.
 \end{aligned}
\]
The exponential inequalities follow from lower Taylor sums. Six eastward marks attain horizontal displacement X. Two vertical marks can also attain X, and the other sixteen marks have horizontal displacement at most 3R. The weighted sum for one mark is at most one, and its unweighted sum is at most \(24e^{-\theta X-c}\le e^{-\theta X/2}\). The disjoint-crossing comparison is unchanged. For a simple path to \((kX,0)\), stop after \(2k\) exits or as soon as the endpoint lies no further right than the current square. Shorter lists have displacement at least \((k-1)X\). Summing over lists gives
\[
 e^{-s\mathbb E T(0,(kX,0))}\le 2k e^{-\theta(k-1)X}+e^{-k\theta X}.
\]
Taking logarithms, dividing by \(skX\) and using convergence of the means proves the claim.

This certificate uses the 80-bit screen, the square-detour lemma and the six-bin readout. It is self-contained and uses no external proof objects.
