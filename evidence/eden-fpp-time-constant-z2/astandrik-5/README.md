# Three auxiliary sites and three potential widths for exponential first-passage percolation

On the undirected nearest-neighbor square lattice with independent Exp(1) bond times, the axial time constant μ(e₁) satisfies

    0.3842918733 ≤ μ(e₁) ≤ 0.435934450.

Here μ(e₁) is the given almost sure limit of T(0,(n,0))/n. Both endpoints come from this one program. I improve the lower endpoint in [PR 419 by @mrcoven94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419) by 0.0001538790 and reduce its upper endpoint by 0.000348886. The interval is about 0.96% narrower. The exact constant is open.

## What changes

For the upper comparison I retain up to **three** additional sites behind the front. One ordinary word now carries eight prices. Each destination has a common geometric lift for every bit. I pack a destination state index and a choice among 2,322 types in 36 bits per slot, with up to four padding bits per batch. This allocation allows the same fragmentation limit as #419. The 12-row calculation ends at 435934450 on scale 10⁹.

The lower comparison extends the signed eight-row correction of #419 from a maximum lag of 4 to **5**. The second correction now resolves 1,288,991 normalized profiles, with the last tail starting after 15 gaps. Both signed tables are proposed by momentum updates. I check the entire system at c=1.373. Every last-level inequality must be nonpositive and a separate split test enforces strict positivity for the stopped comparison. In particular, if Tₙ is first arrival anywhere on x=n,

    E exp(−1.373 Tₙ) ≤ (59/100)^n,    P(Tₙ ≤ t) ≤ exp(1.373 t) (59/100)^n.

Run `python3 -I run.py` with NumPy 2.2.6. Keep assertions enabled. Numeric seed data are decoded with a bounded XZ output. Floating point is used only to propose the six integer tables, and no search convergence is assumed. The checker recomputes all local inequalities with integers. The upper calculation uses only integers. It releases its graph before starting the lower computation. The last line has two fraction strings.

# Upper comparison on the plane

I start with the geometry of [my earlier two-site comparison](https://github.com/astandrik/left-to-solve-biology/tree/bbf18db5db96290c6e4e02b4f02abbc4b3f921d4/evidence/eden-fpp-time-constant-z2/astandrik-4). The fragmentation budget and deeper auxiliary positions follow [PR 419](https://github.com/mrcoven94/left-to-solve-biology/tree/ac506489c3fb2b228730f4ced86f046dbccd1884/evidence/eden-fpp-time-constant-z2/mrcoven94-1).

## Realizing the labels in the plane

Use independent rate-one Poisson clocks on both directions of every bond. A ring out of a reached vertex can reach its neighbor. At each boundary bond exactly one direction matters, so the active outward waiting times are independent exponentials. The reached set has the undirected exponential first-passage law. After k vertices have been reached its birth rate is at most 4k, ruling out explosion.

Our process selects just some of these arrows. Let X be its rightmost column. A pair (lag i, row j) records an actual reached representative at column X−i and row residue j modulo 12, up to a common rotation and reflection. Distinct labels are distinct vertices. A selected vertical arrow always moves to the physical neighbor of its source, including across the seam of the residue labels. Its endpoint need not be near other rows' representatives. We retain it even if the full process reached it earlier. All our arrows have distinct source-direction pairs. By the strong Markov property they have fresh independent residual waiting times. This justifies using a cyclic representation while walking on the plane.

Begin at the origin and use four east arrows along its row, retaining all five sites. Every leader (a row represented at lag 0) has an east arrow advancing X by one. On an advance all existing lags increase by one and the advancing row is rotated to row zero. Any other retained arrival is internal. It preserves X. No decision uses future arrows.

## Ordinary states

Minimum lags and emptiness here refer to ordinary records only. Each nonempty row keeps its minimum lag. Empty rows have infinite minimum. The table specifies the ordinary records. Additional optional sites are kept only when available. A backed leader has lag 1 as well as lag 0.

| Phase | Minima | Largest lag | Additional records |
| --- | --- | ---: | --- |
| G | One leader and no row starting at 1 | 4 | Leader lags 1 and 2, also lag 3 if one neighbor starts at 2 and the other beyond 3, or lags 3 and 4 if one starts at 3 and the other is empty. A neighbor starting at 2 may keep lag 3 if its outer neighbor starts beyond 3. |
| O | One leader and some row starting at 1 | 3 | Leader lag 1, also lag 2 if one neighbor starts at 1 and the other beyond 2. A row starting at 1 can keep lag 2 when either neighbor starts beyond 2. |
| T | Two leaders | 3 | Each leader keeps lag 1 when present. It may keep lag 2 if it lacks lag 1 or if adjacent to the other leader with its outside neighbor beyond 2. Follows the flank rule below. |
| M | At least three leaders | 2 | Each leader keeps lag 1 when present. Follows the flank rule below. |

For a nonempty row with minimum i let j be the least of the two neighboring minima and the phase limit. If i < j, restore every lag from i through j. Denote the entire ordinary set after restoration, including the flank rule, by R.

**Flank rule.** In T consider four consecutive rows A, B, F, E in either order, with A and B leaders, F starting at 1 and E starting at 3 or empty. In M require B a leader, F starting at 1 and E empty, without a test on A. Keep lag 2 of F. If B is backed, store a bit for whether the site is present, and admit arrows to fill it if absent. If B is unbacked its presence can be inferred.

If the configuration first arises because B becomes an unbacked leader, B previously had minimum at least 2. F already started at 1 and E was still beyond 2. Thus the old run in F included lag 2. If F first acquires lag 1 and neither neighbor has lag 1, its ordinary source must be lag 2 in F. Otherwise the site persists. The exact test below is decisive even for arrows from the three extra sites or a change of phase.

**Inductive check.** The seed decodes to precisely the five stated sites. The function `allowed_sites` lists absent sites at smaller lags than the current minimum within the phase limit and refillable backing positions. These are disjoint from R. For each ordinary target with a positive rate in any condition, including an advance, let Y be R with the new arrival, in the coordinates after any shift and rotation. The program encodes Y as a destination word t, restores its ordinary set, and checks R(t) ⊆ Y before any reanchoring. It neither relies on an extra representative to reconstruct a mandatory bit nor assumes any unrecorded site has been reached. Thus even a candidate word that cannot arise from the seed is harmless. Only closure of the realized paths is needed.


## Removing impossible pairs

The implementation filters unsupported combinations, using restrictions on adjacent pairs and backing sites as described in the two-site construction. These tests are used to choose a subset of words. No completeness or reachability assumption is needed. It tests that the seed is in the enumeration, that every effective destination round-trips through its address and has a stored symmetry witness, and that every lift is physically supported, including on extra-only arrows. This finite closure check is sufficient even if the filtering rules are incomplete.

## Fragmentation and the three retained positions

For each lag j from zero to the phase limit, mark rows whose minimum lag is at most j. The fragmentation charge is the sum, over these thresholds, of the number of cyclic components beyond the first. For row minima mᵢ with empty represented by one plus the phase limit this equals

    Σᵢ max(0, mᵢ₊₁ − mᵢ) − maxᵢ mᵢ.

Indeed a leader exists. At thresholds below the largest minimum the cyclic set is nonempty and proper, so each component contributes one rising boundary. All other thresholds have zero charge. The program keeps charge at most six.

Let R be the restored ordinary set. First form potential arrival sites from `allowed_sites` as above. Among sites at lags zero through four that are neither in R nor potential arrival sites, consider those adjacent to a potential arrival site. An empty row is eligible only if it has a nonempty neighbor. A site with lag i, with a neighbors in R and u neighbors in the potential arrival set, scores

    12(5−i) + 3a + 2u − 6 · 1{the row is a leader}.

Choose the top three positive scores, preferring smaller lag and then smaller row. Every missing lag-zero site was a potential arrival site, so these extra sites never advance the front directly. Selection takes place before the following suppression rule.

At charge six, suppress a potential arrival at lag j when its row and both neighbors are all unmarked at threshold j. This suppression removes both ordinary and auxiliary sources for such a target. Every advance is retained. The test only discards arrows, which is permitted for an upper bound. The crucial assertion is closure under every remaining move. For each target with a positive rate in any condition, the code checks the full address round trip, membership in the table, and physical support of the restored destination.

A mask m in 0,…,7 records which chosen positions have corresponding reached representatives. A missing position can be filled from each adjacent ordinary source and from each adjacent present position. A present position also contributes an arrow to each adjacent retained ordinary target. A nonexistent position is inert and its incoming bit stays clear on realized paths.

### A single lift for all three positions

The lookup stores a symmetry of the ordinary word, including its anchor. It maps row i of the canonical destination to ε(i−a) modulo 12. For a reanchored M state this is composed with the recorded row map of that reanchoring. We map every chosen destination position back by the very same map. On an advance all old positions are first shifted by one lag and the advancing row is rotated to zero. A destination position is supplied when its site is in the ordinary arrival set Y. Otherwise, it copies the corresponding bit of a matching old site if one exists, or starts absent. Distinct positions cannot copy a single old site. For each mapped site the code checks disjointness from the restored ordinary set. A state may be forgotten after a transition, but no unsupported representative is assumed. In particular a site at lag 4 can survive as an optional site in a phase whose ordinary cutoff is 3.

### Packing

Each of the three outputs is absent, supplied, or copies one of the three old bits. By the number of copied positions, the 86 legal maps split as 8+36+36+6. There are 27 options for a nonzero combination of an ordinary multiplicity and a subset of optional sources, since there can be at most four sources in total. The counts by number of optional sources are 4,12,9,2. Thus there are 86·27=2322 types. They give arrays of eight multiplicities and eight destination masks. Encode the destination in the high 24 bits of a 32-bit word and the low byte of the type in its other eight bits. The type's high part is in 0…9. Pair these parts into bytes, padding one final high nibble when necessary.

A separate record contains three pairs of entry and exit counts in six bits each. Bits 18,19,20 represent adjacency of pairs (0,1), (0,2), (1,2). For different indices i,j the pair index is i+j−1.

## Integer certificate for the upper estimate

Let d be the ordinary rate, aᵢ and uᵢ the entry and exit rates for site i from and to ordinary data, and χᵢⱼ the adjacency bits. For a missing position i put

    bᵢ(m) = aᵢ + Σⱼ∈m χᵢⱼ.
    Dₘ = d + Σᵢ∈m uᵢ + Σᵢ∉m bᵢ(m).

A sweep with scale S=10⁹ takes an old array V to a new array W. For each packed slot e let rₑ(m) count its sources and let Cₑ(m) use the transferred destination mask. Read V on advances, W on internal arrivals. In decreasing mask order compute

    Wₘ = ceil(( S + Σₑ rₑ(m) Cₑ(m) + Σᵢ∉m bᵢ(m) W_{m∪{i}} ) / Dₘ).

The denominator is positive because an advance is always present. A missing position is filled by adding a bit, so the required W is already available. Ordinary records are processed by phases M,T,O,G, in descending total rank within a phase. The code checks per transition that internal destinations belong to earlier batches and advances read the current or a later batch. All eight prices in a batch are computed before overwriting old prices.

The waiting time to the next arrow has mean 1/Dₘ and each arrow is equally likely. The displayed recurrence and induction over that order of batches and masks prove E[S Y + V(t) | s] ≤ W(s), where Y is time to the next advance and t the resulting record including its mask. Every advance enters O or G and the seed lies in G. Therefore setting B=max(W−V) on all O and G masks suffices. Successive expectations telescope to an upper bound (nB+max V−min V)/S for the mean time to make n advances.

### Preparing V

Starting from zeros, use the coefficients (0,1,3) five times followed by five zeros. After a sweep, subtract the first new price g. With coefficient k>0, also add ceil(k(W₀−g−V₀)/2) to all eight shifted prices in O and G, and reset M and T. This only prepares the next proposal. On corrected sweeps use M storage for the correction terms after all reads from M have finished. The program checks that O and G never read M, even for an arrow available only from optional sites. The final sweep uses no correction and computes B before shifting. No spectral assumption or assumed rate of convergence is used.

## From the restricted process to the axial constant

Run a block of four initial east arrows and n further advances from a single reached site. The block ends at a reached site at horizontal displacement n+4. The number of selected arrows in a block is deterministically bounded, since internal ordinary destinations strictly decrease in batch order and at most three fills precede each ordinary arrival. In particular its vertical displacement is bounded in absolute value by some Hₙ.

Restart at the last site and independently reflect the whole policy vertically with probability one half in each block. Translation invariance and fresh clocks imply independent, mean-zero vertical displacements. The expected absolute displacement after k blocks is at most Hₙ√k. Follow fresh vertical arrows back to row zero. Consequently,

    E T(0,(k(n+4),0)) ≤ k [4+(nB+max V−min V)/S] + Hₙ√k.

Divide by k(n+4). With n fixed, send k to infinity and apply Fatou's lemma to the nonnegative passage times with their known almost sure axial limit. Then let n grow to get μ(e₁) ≤ B/S. This argument uses the plane throughout.

## Upper computation sizes and arithmetic

| Phase | Words | Address capacity |
| --- | ---: | ---: |
| M | 3,291,146 | 5¹¹ + 6⁹ |
| T | 4,734,601 | 9·4¹⁰ + 2·26·58·4⁶ |
| O | 4,503,917 | 5¹¹ + 8·5⁹ |
| G | 2,905,521 | 35·4⁹ |
| Total | 15,435,185 | |

There are 279,760,141 packed slots and 123,481,480 conditional prices per sweep. The last maximum is over 59,275,504 start prices. A separate checker reconstructed the physical transitions on the exported words and tested 279,760,141 lifts over 2,238,081,128 bit conditions. It used the identical upper functions extracted from the standalone version. The graph has 12,434,795 ordinary words with all three optional positions, 6,593,844 positions beyond the phase limit, and 10,021,685 slots available only from extra sources. The final price bound is 435934450/10⁹.

All addresses are in signed 32-bit range. Frames, at most 23, sit above 25 index bits. A stored optional index is in −1,…,59. A temporary index on an advance can reach 71 and uses at least 32 bits. The maximum multiplicity encoding is at most 60 in a signed byte. Entry and exit counts are at most four, with all three pairs and three adjacency bits fitting in 21 unsigned bits. The destination index is at most 15,435,184 and fits in 24 bits. The low array is unsigned 32-bit. The unpacked key is below 2322 and the flat index is below 123,481,480. The index ranges used by the clipped lookups are checked, and no clipping of a price index is needed. A batch has at most 24,000·72 slots. Old M storage provides 26,329,168 cells for 7,409,438 residuals.

Every ordinary event count is at most 96. Each additional position contributes at most four incident arrows in any particular condition, so Dₘ≤108. Price entries are checked within ±2S before storing them as signed 32-bit values. The code widens the operands before the slot multiplication. Price-weighted sums, numerators and correction proposals use signed 64-bit arithmetic. By induction on masks the rounded conditional results are within ±3S even before their stronger check, since at least one arrow advances and uses a price bounded by 2S. Equivalently, if all fill destinations have absolute value ≤3S, the absolute numerator is at most 3S Dₘ. Including rounding, a bound of 325S+108 suffices. The correction before checking is smaller than 14S. Subtraction in place is used only after checking both extremes.

# Lower comparison by three overlapping window lengths

## Faster process

Fix a positive target n. Restrict paths from the origin to the line x=n to the box [−N,n] × [−N,N] for N≥5. On the 2N+1 rows place integer heights Hᵢ with an additional cyclic seam, covering all positions up through the height on each row. Each height increases by one at rate one. For each adjacent row j and every height a satisfying Hᵢ<a≤Hⱼ it can also jump to a at rate one.

Start the covering chain with H₀≥0. Use the same oriented Poisson arrows as the box process and additional independent ones outside it and across the seam. A discovery in the box either lies in a covered half-line already or has exactly the arrow needed to cover it. A west arrow never leaves the covered half-line. Thus the first passage time σ for a height to reach n is no larger than the box time. From any deterministic starting vector below n the stopped process is finite-state and σ finite almost surely by its east moves. For a profile already at n or beyond it, use σ=0.

## Local inequalities

Take q=59/100, θ=−log q and c=1373/1000 for the final test. For a window u of length r, put M=max u, w(u)=q^(−M) and xᵢ=min(D,M−uᵢ). At r=6,7,8 use D=13,8,5 respectively. At each length use a reversal-symmetric integer table g and a reversal-antisymmetric integer table f. Define the potential G(u)=w(u)g(x), transfer J(u)=w(u)f(x) and Vᵣ as the sum of G over forward cyclic windows.

Let I(u) sum the changes in G from the east and internal vertical moves, and X(u,z) those from the outside neighbor of the last row, at height z. Use

    E(u,z)=I(u)+2 X(u,z)−cG(u)+J(u).
    Aᵣ(v)=E((v₀,…,vᵣ₋₁),vᵣ)+E((vᵣ,…,v₁),v₀).

The sum of Aᵣ over all cyclic (r+1)-blocks is 2(L−c)Vᵣ for generator L. Both orientations have the same internal terms and opposite transfers. Each exterior input occurs with the factor two.

Let B₆=A₆. For r=7,8, with u and t the first and last r rows of v, use

    Bᵣ(v)=Aᵣ(v)+[w(u)Rᵣ(x(u))+w(t)Rᵣ(x(t))]/2.

At each width r=6,7 the scanner groups the bounds on Bᵣ(v)/w(v) by the next, coarser profile x(v), takes their maximum and includes the reflected profile. This produces the reversal-invariant Rᵣ₊₁. Each word is the prefix of one block and the suffix of another. The signed residual is therefore paid exactly once. Summing and applying the last test gives

    2(L−c)(V₆+V₇+V₈) ≤ Σ B₈ ≤ 0.

A positive intermediate defect is allowed. The final bound has to hold directly, without a cyclic allowance. For positivity split every six-row contribution equally over its two extensions, then split the resulting seven-row contributions again. In each longer window at least one of its two shorter subwindows attains the longer window’s maximum. Write m₆=min g₆ over normalized words and mᵢ=min(0,min gᵢ) for i=7,8. Each eight-window receives at least

    w(v) (m₆ + 2m₇ + 4m₈)/4.

The checked positivity of the numerator and m₈≤0 imply m₆/2+m₇>0 as required for the second split.

## Finite scanner and infinite gaps

Work in units of w(u) and include the transferred charge in U(x). Start with f(x)−floor(cg(x)) and add ceil(Rᵣ(x)/2) when r>6. For an east step at a zero lag, raise the other lags by one up to D and add ceil(g(new)/q)−g(x). At a positive lag use the change in g on decreasing that lag by one. At lag D take the maximum of that change and zero, covering both true lag D and all larger lags. For a vertical input from j to i sum differences over new lags in [xⱼ,xᵢ). If the new true lag is still at least D, both clipped lags equal D and the change is zero. The calculation uses integer prefix sums.

Write W(x,t) for U(x) plus twice the corresponding exterior sum into the last row, from a neighbor at lag t. For equal window maxima enumerate every x with a zero and t=0,…,D for which y=(t,xᵣ₋₁,…,x₁) has a zero. The test is W(x,t)+W(y,x₀). Inclusion-exclusion gives (D+1)^(r+1)−2(D+1)D^r+D^(r+1) such pairs. Signed scans test for a zero lag directly. At width six, positivity on the normalized support and zero entries elsewhere give the same test.

For unequal maxima reflect if needed so the final row is m≥1 above the first window. Write yᵢ=min(D,xᵢ+m), Pₘ=(y₀,…,yᵣ₋₂,0), Yₘ=(0,yᵣ₋₁,…,y₁). The bound in units of the higher maximum is computed by

    Z₀ = W(x,0),
    Zₘ = q Zₘ₋₁ + 2 (g(Pₘ)−qᵐg(x)),
    Hₘ = Zₘ + W(Yₘ,y₀).

Each new height rescales all previous terms by q and adds its two exterior contributions. In integers round qZ up and successively floor the discounted g down, even for negative values. Every resulting H is an upper bound.

For equal maxima the next key is (x,t) clipped to the next cutoff. At a positive gap it is (x₀+m,…,xᵣ₋₁+m,0) clipped to the next cutoff. Earlier clipping is harmless since cutoffs decrease. At gaps m≥D this key is fixed up to reflection. For p=(0,D,…,D), define H∞=U(p)+2g(p)/(1−q). After D the arrival site is the reversal of p and the higher outside contribution is zero. Continue the real recurrence past the last explicitly scanned gap L, using the computed H_L as an upper bound. Then

    H_{L+k} ≤ qᵏ H_L + (1−qᵏ) H∞ − 2 k q^(L+k) g(x).

Since k qᵏ(1−q)≤q(1−qᵏ), the maximum of H_L and H∞+2q^(L+1)h/(1−q), with h=max(0,−min g), suffices. Use L=D on the first two levels and L=D+10=15 on the last. With Q=59,P=100 and T=(P−Q)U(p)+2P g(p), insert ceil((T+ceil(2hQ^(D+1)/P^D))/(P−Q)) into the saturated envelope cell of each intermediate level. The inner ceil is unnecessary on the positive first level. Check T P^15+2hQ^16≤0 separately on the last level.

## From the generator to the axial constant

For this fixed cycle take I to be the infimum of V=V₆+V₇+V₈ over starts with H₀≥0. I is strictly positive by the window split and finite by the flat profile. At stopping rotate a highest row to zero and subtract n from all heights. The result qualifies for the infimum. Translation scales the potential, so V at stopping is at least q^(−n)I. The finite-state generator inequality makes exp(−c(t∧σ))V(H(t∧σ)) a nonnegative supermartingale. Fatou and the covering property give

    E exp(−c T_box) ≤ E exp(−c σ) ≤ q^n V(H(0))/I.

The box law is independent of the chosen starting vector of the covering chain. Take the infimum over these vectors without assuming it is attained. On common undirected edge weights the box times decrease to Tₙ because every finite path first reaching the line fits in a large enough box. Bounded convergence gives the transform above. For any b<θ/c the probabilities of reaching (n,0) by bn are summable by Markov's inequality. Borel–Cantelli and the given almost sure limit imply μ(e₁)≥θ/c. The first 32 positive terms of θ=2 Σ_{j≥0}(41/159)^(2j+1)/(2j+1), evaluated as fractions and divided by c, give the lower endpoint rounded down to ten decimal places.

## Proposal, integer ranges and counts

The symmetric and antisymmetric seed streams are the requantized data of PR 419, decoded only as starting values. The six-row grid grows from D=11 to 12 and 13. At search rate 1.3741 the first envelope guides 204 seven-row updates. At test rate 1.373 we recompute R₇ and form R₈ from the resulting seven-row defects, then perform 180 signed updates at width eight, with negative clipping 0.0012 and floor −0.01. Both signed levels use update gain 0.76 and momentum 0.72, reduced to 0.10 for the final 22 steps. The actual rounded arrays must pass the integer tests. In particular a nominal search floor is not used as a certified integer lower bound.

Use units S=10¹⁰ in this part. The program checks g₆>S/5 on normalized words, 0≤g₆≤16S on the grid, −S/2≤g₇,g₈≤S and all |f|≤64S. Each of the two transferred envelopes has magnitude at most 10¹⁴ on its checked support. The sentinel −10¹⁶ is excluded there. The signed 64-bit products of any g and the rate numerator are below 3.2·10¹⁸ in magnitude. There are at most 8 east, 7·13 internal and 2·13 weighted exterior changes with individual magnitudes at most 48S. Thus |W|≤96S+5·10¹³+1+125·48S<1.2·10¹⁴. By the geometric recurrence |Z|<1.3·10¹⁴ including repeated downward errors of less than 1/(1−q) in the discounted g. Even 59Z+99 is below 8·10¹⁵ in absolute value. Addresses fit 32 bits. The largest full profile grid has 14⁶ entries. The final signed-tail products, positivity and rational logarithm use unbounded integers.

| Rows | D | Profiles | Equal cases | Unequal finite cases | Worst equal | Worst unequal |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 13 | 2,702,727 | 33,011,369 | 35,135,451 | 111,701,885 | 74,264,924 |
| 7 | 8 | 2,685,817 | 22,075,201 | 21,486,536 | 16,032,657 | 7,371,745 |
| 8 | 5 | 1,288,991 | 7,343,321 | 19,334,865 | −422,520 | −421,491 |

The minima used for the split are 3,174,609,244, −1,000,000,015 and −99,999,998. Four times the lower coefficient is 774,609,222. The cleared tail numerator is −853241358604821429147954035398831484164. A separate C++ implementation reconstructed the envelopes from six integer arrays and checked all 138,386,743 finite cases.

The signed intermediate transfer is essential here. At width seven T=−1630831598. When h=1000000015 the tail contribution to the saturated cell is +2482137 after rounding. Omitting that correction merely because T is negative would be unsound. A scalar replay used exactly the same six array hashes. The lower-rate negative control at 1.368 failed in the same checker. The SHA-256 digests of the little-endian int64 arrays in order g₆, f₆, g₇, f₇, g₈, f₈ were

    0ed986c3db6110229bda120c446c3983c4615b619ce4eed20a32d919c437c33c
    d1215da72a4e9cdb0219954f5d3fd8b36554a42b440cdd0c5c0a69ff0b7b5d79
    e5493d0d008f453c20eb8d0fdfd6146996aff195fc8167a65d022770893319ef
    ada54c04146620a7a04e1c4669e3ccdaee77f880ce92824f90eec685b0ebce1d
    d670897dd12029193ad5b025c17cb8e3ffd428bc480f33fbd7f9e44fea75ee1a
    26e86628a532870d09bf42c26e6d000977d6bbc3d07a7d426ab3eaf68c61500a

## Credits and reproducibility

This is an adaptation by @astandrik using OpenAI Codex (gpt-6). In [PR 419](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419) @mrcoven94 introduced the variation cap, the extended range of auxiliary sites, a requantized seed, the shorter proposal schedule, the momentum update, and the transfer to width eight with the longer gap scan. I used the lower implementation from commit ac506489c3fb2b228730f4ced86f046dbccd1884, changed the resolution, replaced its last-level extrapolation with the seven-row momentum update, revised the rate and checked ranges, and adapted the upper construction from my desk #5182 to the three-site policy with the cap of #419. The three-site geometry, joint three-bit transfer, 36-bit slot encoding and eight-price calculation were developed here.

The six-row potentials build on @aaroncaoyiran258 in [PR 398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398), the stopping argument on @TheBeems in [PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382), the seed on [PR 366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366) and earlier PRs 327, 331 and 345. See also my [PR 383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383), [PR 417](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/417) and @TheBeems's [PR 411](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/411). The signed seven-row correction, its tail allowance and the suffix grouping come from my earlier work.

The upper graph follows @lucasfreund2-cmd's [PR 375](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375), following #361, #342, #334, #279 and earlier contributions by green87945, rajsqr, vick33, ururk and matthew-walters. The single conditional site and sparse ranks follow @aaroncaoyiran258 on desk #4748 and #4798. The flank rules, two-bit coupling, independent placement checks and delayed corrections follow my [PR 409](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/409) and desk #5182. Earlier related notes include #4081, #4386, #4839, #4881, #4938, #4948, #4959, #4967, #5016, #5035, #5068, #5159, #5182, #5184, #5194 and #5206.

The independent postchecks described here used separate resources. The public interval is produced by run.py alone, with no external data, no compiler, no precomputed graph and no network.

<details>
<summary>Apache License 2.0 for the adapted program</summary>

```text

                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright [yyyy] [name of copyright owner]

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
```

</details>
