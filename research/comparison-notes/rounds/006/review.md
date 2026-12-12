# Review of the flat complement and bounded contact

**Verdict.** The local statements of [Round 4](../004/Result.md) and [Round 5](../005/Result.md) hold under the stated frame and boundedness assumptions. I found no gap in the passage to the cleared equation. The three-mark corollary is conditional on its local presentations. A particular caution at infinity is detailed below.

## Signs and frames

I used [AKS37 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/103-marked-pencil-and-tate-hodge-interface.md) and [RA194 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/7e6ff83ca03c718f100e364259b7736fd7bf13e4/research/relative-addition-geometry/82-hodge-residue-and-frobenius-jet-cost.md) as inputs. On Tate, the short abscissa shifts by +1/12, so b = η − E₂ω/12. Tate has c₆ = −E₆. Equality of j gives h²/c³ = E₆²/E₄³. Thus s = −hE₄/(cE₆) satisfies s²E₄ = c and −s³E₆ = h. Its constant term −4 permits r² = s over an unramified extension at p≥5. The relative short coordinate changes by r², the differential by 1/r and η by r. Dividing the Legendre generator by r gives b + (T+sE₂)ω/(12s). This verifies the sign, the unit factor on the affine splitting coordinate, and independence of the square root for the line.

An independent connection check is B_L = s⁻¹ dlog q from the coefficient of η_L in ∇ω_L. The dr term contributes only along ω_L. The residue 2/(−4) = −1/2 agrees with RA194. In particular stability of the line does not require its Legendre-normalized generator to be flat. For b+fω the two coefficients in its covariant derivative are f dlog q and df, giving the claimed Riccati equation. The uniqueness proof uses regularity at zero and characteristic zero.

The quadratic coefficient of T_flat is −12+4·720/256 = −3/4. This gives 1/16 for the quadratic coefficient of w_flat and −3/8 for that of the normalized cubic derivative. Reflection by H−U reverses the sign of the monic cubic and of the differentiation variable, so the derivative scaling is again M². The stronger congruence and the exceptional valuation at 5 follow. For the symbol J in both results see [Round 2](../002/Result.md), where J = B²/gcd(B²,F′(u)).

## From geometric horizontality to the precise Lean input

Let O be the complete mixed-characteristic DVR, K its fraction field and π a uniformizer. Use K[[Y]] for regular series and O[[Y]][1/π] for series with a **single uniform** bound on denominators. Assume the stated pure frames with parameters c_s Y² V_s and c_t Z² V_t, integral unit series V_s,V_t, and an integral pointed substitution Z=F(Y) with generic order k≥1 and finite special order m. The pullback fixes constants.

Write λ_s and λ_t for the respective logarithmic derivatives in Y after substitution. For a matrix with columns (a,c) and (b,d), horizontality reads

    c′=0,   a′=−c λ_s,   d′=c λ_t,   b′=a λ_t−d λ_s.

The first column forces c=0 by the residue 2 of λ_s. Thus a,d are constants, and residues in the second column give d=ka. Generic invertibility gives a≠0. In particular no inverse bound is needed. Putting h=b/a preserves boundedness because the divisor is a field constant. For A=F/Y^k one has

    2 A′/A = h′ − F′ V_t′(F)/V_t(F) + k V_s′/V_s.

The two terms involving V are integral because F is pointed and the constant terms of the V series are units in O. Differentiation preserves a uniform denominator bound. The right side divided by 2 therefore belongs to O[[Y]][1/π]. This step allows a finite additional scalar denominator even at 2. The division by A is initially legitimate only over K[[Y]], since A(0)≠0 in K. No bounded inverse for A was used. Choose t≥0 making the entire right side after division by 2 integral upon multiplication by π^t, and call the result D. Multiplying by A and using the coefficientwise injection into K[[Y]] gives the identity in O[[Y]]

    (C π)^t · derivative A = A · D.

The first m−k coefficients of A vanish in the residue field and the next is nonzero by the definitions of the two orders. Taking ρ the residue map gives exactly the kernel and factorization assumptions of [Shtuka.bounded_contact](../../formal/Contact.lean). Its saturation by the prime C π is justified by this nonzero reduction. Iterating the derivative and cancelling the scalar factorial forces A(0) to divide the coefficient at m−k. This rules out m>k even when p divides m−k. The short characteristic-p lemma alone would miss such excess orders.

I inspected the Lean source and recorded axiom report. I did not rebuild Lean. The checked implication starts with the cleared equation. In particular the matrix identities, frame choices and the passage from boundedness to D remain mathematical inputs outside that file.

## Attempts to weaken the assumptions

* For the second lift A=F/Y has constant p and leading residual term Y^(p−1). It is invertible over K[[Y]] and fails the contact criterion over the bounded ring. This distinguishes pointwise formal regularity from boundedness. In the explicit logarithm expansion a new record at m contributes valuation −m−v_p(m) at degree m(p−1), strictly below earlier contributions and the integral-unit logarithm bound. The record argument also detects the radius boundary using m=p^j. The denominator exponent is understood to be nonnegative.
* At infinity a change of base parameter alone need not give the raw Legendre family a Tate frame of the required type. With λ=1/Y and raw abscissa U=W/Y, the raw equation becomes y²=Y⁻³W(W−Y)(W−1). Identifying it with the normalized Legendre family via the obvious scaling requires a square root of Y. This is a ramified parameter change even after extending constants. Thus one must justify the presentation separately, use a specified twist, or keep the three-mark statement conditional as written. At a fixed primitive arithmetic triple in the H cusp, scaling by L instead uses a local unit. There is no analogous obstruction to that pointwise normalization.
* With g integral and a reduced terminal coefficient the denominator in the orbit update is a unit. Each step gives one valuation layer up to the stated precision ceiling. An infinite exact chain forces the flat line. A pure map alone does not impose the line update, and the geometric requirement on a rational grid lift remains unproved. No comparison of mixed objects, global degree or real norm follows.

I reran the two capped arithmetic checkers. They reported 1,168 Legendre specializations, 7,520 series-prefix comparisons and 4,352 rescaling tests. These check the arithmetic fixtures. The connection identities above use the supplied pure de Rham inputs.
