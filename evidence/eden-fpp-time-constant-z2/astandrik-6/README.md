# Independent lower certificate for axial exponential first-passage percolation

For independent mean-one exponential passage times on the undirected square lattice, the axial time constant satisfies

    0.3842918733 ≤ μ(e₁) ≤ 0.466750898.

This contribution improves the lower endpoint 0.3841379943 in [PR 419](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419) by 0.0001538790. The contribution uses a deeper eight-row correction and a new momentum proposal. The upper endpoint is only the small supporting calculation from my PR 383. The exact constant is open.

## Why this version

An independent reviewer in desk #5393 exhausted the 600-second limit while testing the [combined program in #5293](https://github.com/astandrik/left-to-solve-biology/tree/5612d37d459941b8b780998e0778e9ceb67b7722/evidence/eden-fpp-time-constant-z2/astandrik-5). This standalone program isolates the lower result. It omits the large optional-site graph and retains the entire lower calculation, including both envelope transfers, all signed tail tests and the positivity check. It evaluates a short three-column comparison for the other endpoint. This program does not certify the sharper upper result of the combined file.

Run the included Python program with Python 3.12 and NumPy 2.2.6, assertions enabled. It needs no network and no external files. Only the proposal uses floating point. Every final inequality is recomputed in exact integers with outward rounding. On my machine all six final SHA-256 digests and all 17 numerical control records of the lower calculation agreed with the original joint program. The earlier scalar postcheck used the same six arrays and independently enumerated the 138,386,743 cases.

For a finite box the oriented Poisson construction below has the undirected exponential first-passage law. Give both directions of each edge independent unit rate clocks. A ring out of a reached vertex can reach its neighbor. At a boundary edge only one direction is usable and its residual waiting time is a fresh exponential. At most four times the number of reached sites bounds the total discovery rate, excluding explosion in the plane.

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

## Recomputed upper endpoint

For completeness the upper calculation is the six-row, three-column comparison from my earlier certificate. A set bit represents a real reached vertex at lag 0, 1 or 2 from the current column X, with a specified row residue modulo six. Start with one vertex at the origin. Any selected directed clock out of a representative reaches a physical neighbor. Even across the residue seam one follows the actual arrow. The only possible change to X is an east arrow from lag zero. On such an advance increment all lags, drop those past 2 and add the new leading site.

For each of 258,048 masks with a nonempty front, use unit-rate arrows to absent sites in this window and each possible advance. Given old integer prices V, the new price W is the ceiling of (10⁹ plus the sum of destination prices) divided by the number of arrows. Use V after an advance and W internally. Internal arrivals set a zero bit, so decreasing integer order gives every internal price in time. Keep one actual reached representative per bit and use fresh increments of the Poisson clocks at every stopping time. Induction at the next event shows that expected time to advance plus the terminal V/10⁹ is at most W/10⁹. Eight sweeps count 4,669,440 arrows each and give max(W−V)=466750898 on the last one.

Sum over n advances. The potential terms telescope with a bounded endpoint correction. A block from a single site ends at an actual reached site n columns east, with deterministically bounded vertical displacement since there are finitely many internal moves per advance. Restart with an independent random vertical reflection after every block. For fixed k,n all selected arrows lie in a deterministic finite box because each ordinary arrival increases the occupied set before the next advance. Translation invariance and independent future increments give independent block displacements of mean zero. After k blocks the expected cost of following vertical arrows back to the axis is Oₙ(√k). Dividing by kn, taking k to infinity using Fatou's lemma and the known axial limit, and then taking n to infinity proves the stated upper endpoint.

## Credits and source

Adapted by @astandrik using OpenAI Codex (gpt-6). This separates the signed three-level calculation I first shared in #5293 from the more expensive upper graph following the timeout reported in #5393. [PR 419](https://github.com/mrcoven94/left-to-solve-biology/tree/ac506489c3fb2b228730f4ced86f046dbccd1884/evidence/eden-fpp-time-constant-z2/mrcoven94-1) by @mrcoven94 introduced the requantized seed, the shorter proposal schedule, the momentum update and the transfer to width eight with the longer gap scan. I adapted the final level to lag 5, changed its update method, checked the signed residuals at rate 1.373, and bounded the decoding of the numeric seed. The two-scale signed correction and upper comparison are from my earlier work in [PR 417](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/417), [PR 427](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/427) and [PR 383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383).

The six-row potentials build on @aaroncaoyiran258 in [PR 398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398), the stopping argument on @TheBeems in [PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382), the seed on [PR 366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366) and earlier PRs 327, 331 and 345. See also my [PR 383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383), [PR 417](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/417) and @TheBeems's [PR 411](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/411). The signed seven-row correction, its tail allowance and the suffix grouping come from my earlier work.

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
