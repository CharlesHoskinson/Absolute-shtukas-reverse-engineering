# Linear audit and the four surviving orbits

I confirm [places.py](places.py)'s elimination on its marked local inputs. Assuming the integral reference lift from Round 32 and the synchronized spaces of Round 27, the odd and real tests already cut out **all** normalized mod-32 candidates locally integral everywhere, including at two. There are 2^20 such pointwise cocycles. Their mod-16 reductions give all four reported orbits. These tests cannot select the integral orbit.

## Local elimination

For generator values X,Y on arithmetic Frobenius and inertia, the cocycle equation from FI=I^p F is

    (1−J^p) X + (F−1−J−⋯−J^(p−1)) Y = 0,

where F,J now act on the dual. The prime-to-two inertia kernel is invisible on this Tate representation and to additive cocycles there. The tame relation suffices for extending the assignments, by the tame presentation and continuity on all finite reductions. At infinity the condition is (1+conjugation)X=0. Real degree one agrees with the modified convention. Coboundaries can be lifted by lifting their degree-zero coefficients.

For modulus N the pinned diagonalizer gives LAR diagonal with invertible L,R. All five finite pivots are nonzero. The tuples at 3,5,7,17,43 are respectively

    (2,2,2,2,2), (2,2,4,4,4), (2,2,2,2,2),
    (2,2,4,8,16), (2,2,2,2,2).

At infinity there are three pivots 2 and two genuine zero rows by the diagonal sign action. Lift the operations integrally. Dividing each nonzero row of LA by its pivot d gives an integral row equal modulo N/d to the corresponding row of R⁻¹. These divided rows are independent modulo two. They span the saturated relation module since the rank is already maximal at finite places and exactly three at infinity. Thus testing them modulo 32 is equivalent to lifting to the integral kernel. There is no truncation issue since N/d≥32. I checked the rows at both 2^20 and 2^26 with both finite frame scales and obtained identical reductions.

## Global elimination

Every correction column has entries divisible by eight. Multiplying each reduced equation and its right side by the odd orientation is invertible modulo four. The [replay source](places.py) matched exactly under capped Python with bytecode disabled. The 28 by 21 matrix has three unit pivots, nine pivots 2 and nine free **columns**. The additional zero rows impose zero transformed targets. Thus the mod-four solutions number 2^(9+18)=2^27. The last seven variables enter multiplied by two, so quotienting their redundant high bits leaves 2^20 tuples. They are distinct pointwise by the independent seven binary characters on each row, extracting odd low bits first and high bits second. This includes the negative unit, even though some changes are coboundaries.

Only free columns of R can change the odd parity projection. Pivots 2 allow changes by two only. The computed image is the full nine-dimensional I₅ translated by mask 2340. The stable subspace I∞ has dimension seven and is contained in I₅. Thus the four pairs (6,14), (10,14), (6,210), (10,210) represent cosets of pointwise corrections relative to V in the fixed root convention. The numbers are squareclasses. They do not name four integral lifts or four conjugacy classes of embeddings.

## Why the dyadic test cannot shrink this set

Fix one normalized integral lift Y. Write U₂ for **pointwise** global mod-four cocycles with locally integral reductions everywhere. By [Round 27](../027/Digits.md) their mod-two image is I₅ of dimension nine. The zero-residual part is exactly twice the pointwise U₁ of dimension eleven. This uses division of even cocycles and naturality of the local integral connecting map, with no injectivity assumption on cohomology. Thus U₂ has 2^20 elements.

Every Z in U₂ satisfies Z₀=Z₄=0 modulo four and Z₂ even. Indeed match its residual by an AP137 synchronized F₅ lift locally integral through eight. The extreme fourth-power evaluations on that lift vanish modulo four by [CB76](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/55-actual-marked-evaluation-at-two.md) and A182. Its residual is odd-supported. The remaining term comes from twice U₁, which is odd-supported by [Residual](../027/Residual.md). Hence Y+8Z satisfies all the Round 33 projections. It also satisfies every local integral test at precision 32. By distinctness and the matching count it exhausts the computed 2^20 candidates. In contrast actual normalized integral lifts give only 2^14 pointwise reductions at 32 and one I∞ orbit at 16 by [Round 33](../033/shadow-review.md).

Even requiring a global lift to modulus 256 together with local integrality through 32 still leaves all four mod-16 orbits. For any desired I₅ difference use the same AP137 F₅ lift multiplied by eight and added to Y. More generally, at global precision 2^N for N≥8, retaining local integrality through 32, the mod-16 differences from Y are exactly J_(N−3,2) by pointwise division by eight and the local boundary sequence. The extreme-coordinate condition remains automatic by CB76. Thus [AP146](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/85-strict-termination-and-all-synchronization.md) leaves four orbits at N=8, two at N=9,10, and one at N≥11. These are statements on images. They do not identify which representative is the final one.
