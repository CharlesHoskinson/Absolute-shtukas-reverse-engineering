# Fourth roots for the projected characters

Use [the marked fields](../047/Detection.md), the ten coordinates on N in [Round 45](../045/Result.md) and the marked root identification of [Round 31](../031/good-review.md). This construction is for evaluating the residual character. The direct Frobenius check of the seven-factor candidate does not depend on it.

Let P,Q be the marked eighth points, V=P+Q and X,Y the respective lifts of P,Q under multiplication by eight, so they have order 64. Write f(T,Z) for the Miller function of divisor 8(T)−(8T)−7(O), evaluated at Z and normalized by the line and vertical factors of [miller.py](miller.py). Put J(T,Z)=f(T,Z)/f(Z,T) for T of order eight. Then use

    x=J(Q,X), y=J(V,X), z=J(P,Y), w=J(V,Y),
    (M₁,M₂,M₃,M₄)=(1/x,z/w,y/x,z).

Weil reciprocity gives J(T,Z)⁸=f(T,8Z) when the points used are disjoint away from the origin. The shared pole at O gives no sign because its orders are eight and seven and the normalized leading coefficients to the opposite powers have quotient one. Translating Z by W in E[8] multiplies J by the Weil pairing e₈(T,W) in the convention e₈(P,Q)=ζ₈. Indeed writing the Miller function of Z+W relative to those of Z and W introduces the inverse eighth power of the chord with divisor (Z)+(W)−(Z+W)−(O). Reciprocity with this chord cancels its value against the ratio of f(T,−) values. The ratio identity extends across exceptional chords by equality of rational functions. The signs are also checked by reduction.

Consequently for n with matrix I+8(A,B,C,D) in row order, the factors M transform by ζ₈ to the powers A,B,C,D respectively. Their eighth powers are the following elements of E8.

    q₁=1/f(Q,P), q₂=f(P,Q)/f(V,Q),
    q₃=f(V,P)/f(Q,P), q₄=f(P,Q).

Use t=√2 and the signed eighth roots Λ₈ of λ⁻¹ and Mμ of μ. The ten quartic radicands in order are

    q₁, q₂, q₃, q₄, t, Λ₈/M₃⁴, Mμ/M₂⁴, 3, 5, 7.

The first four fourth roots are Mⱼ². For positions six and seven take the marked 32nd roots divided by M₃ and M₂ respectively. Their exponents in ζ₈ are v/4−C and w/4−B for the two radical logs v,w, both even. Thus their fourth powers belong to E8. Their squares as radicands are 1/(a q₃) and d/q₂ by the marked eighth-root identities. [roots.py](roots.py) extracts these two square roots in the tower and resolves their signs at 2857. The two values there are 1255 and 300. The [point calculation](miller.txt) compares all ten characters against the independently computed matrix and radical coordinates in one frame at each of 32 primes. This sample checks the conventions. The transformation law supplies the argument for all n.

For a candidate α, fix R⁴=α. If σ acts on i by exponent e=±1, the character on N of σR/Rᵉ is e C_(σ⁻¹). Indeed nσ=σ(σ⁻¹nσ) and applying n to the ratio gives this exponent by conjugation. Thus σ(α)/αᵉ divided by the corresponding product of ten radicands should be a fourth power in E8. An exact fourth root gives a common comparison across places up to a fourth root of unity. The choices must still be used consistently in the full corrected word.

## Exact comparison factors

[bridge.py](bridge.py) computes the quotient for S,U,A,C,D, representing each exponent by −1,0,1,2, and uses the [tower algorithm](../031/tower.py) to take two successive square roots. The [output source](bridge.py) gives the exponents. All five reconstructed fourth powers equal the required quotients exactly in E8. No sign or fourth-root choice is required for this check. For subsequent evaluation, retain the deterministic roots returned by the script. It is still necessary to compare them against the local action and to include the five correction words.
