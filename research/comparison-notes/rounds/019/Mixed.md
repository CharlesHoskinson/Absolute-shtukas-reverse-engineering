# The mixed overlap symbol at 25

**Result.** The integral Bockstein of AP176's first-bottom class has exact order **5**, including on the ordinary M=25 overlap. The mod-25 reduction of that integral degree-two product also has order 5. These statements concern different groups from the original finite degree-one cup. For the latter the argument leaves an explicit secondary class whose vanishing would give order 5 and whose nonvanishing would give order 25.

## Inputs and notation

Use [AP176 §§1–2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/109-ordinary-weighted-cup-overlap-obstruction.md), including the coefficient-root base change, and write R for its ordinary overlap. Put X=g−1 and Y=rV₁, with r^25=5. We have XY=0, 5X=0 and X^25=0. The last equality follows from (1+X)^25=1 since all interior binomial coefficients are multiples of 5. Both 1+X and 1−Y are units. For the actual first-bottom projection,

    α = [g^128]₂₅ ∪ K₂₅(1−Y) ∈ H¹_syn(R,Z/25(2)),
    β₂₅ α = ±128 K(1+X) ∪ K(1−Y) ∈ H²_syn(R,Z₅(2)).

Here K is the integral degree-one Kummer class. The second line is AP176's coefficient-triangle identity. The degree-zero class in the first line is an actual root of unity, not the reduction of K(g).

## Integral Steinberg identity from the local power-map input

I use [AP164–165](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md) at their stated ordinary scope. They give the syntomic trace for a monic power map by base change, the projection formula, and the actual Kummer norm for 1−Z. This avoids relying on the generic étale relation in [AP64](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/38-original-unit-symbol-lift.md) on this singular ring.

For any u,1−u units put u₀=u and adjoin uᵢ₊₁ with uᵢ₊₁⁵=uᵢ successively by finite free power maps. Every uᵢ and 1−uᵢ is a unit. Write sᵢ=K(uᵢ)∪K(1−uᵢ). Then

    sᵢ = 5 Tr_{i+1/i}(sᵢ₊₁).

Indeed the second Kummer factor is a norm and the first pulls back to 5K(uᵢ₊₁). Composing the successive traces down to R produces classes hᵢ in the same H² with h₀=s₀ and hᵢ=5hᵢ₊₁. This is compatible divisibility, stronger than mere membership in every 5^i H².

Here is the elementary completion step for the derived 5-complete integral syntomic complex C. The fiber of 1−shift on ∏ C for transition 5 is zero. In fact this holds on every derived reduction C/5^m since the weighted shift is nilpotent there and the finite geometric sum is inverse. Products and fibers commute with the inverse limit defining the complete complex. Since cohomology commutes with products of these complexes, 1−shift is injective on ∏ H²(C). Applying this to (hᵢ) proves s₀=0. This uses the continuous integral coefficient convention of AP164–165 and AP176. For finite Kummer pairs alone it suffices to take a single power map of degree 25.

## A mixed-symbol identity with no Dennis–Stein presentation assumption

Write {A,B}=K(A)∪K(B). For xy=0 the following balancing relation holds whenever all displayed factors are units and c,c−1 are units:

    {1+x,1+y} = {1+cx,1+y/c}.

To see this set a=c/(c−1). Then a and 1−a are units and

    U=a(1+x)(1+y/c),     1−U=(1−a)(1+cx)(1+y).

Use Steinberg on these expressions and subtract the two specializations with x=0 or y=0, adding back the one with both zero. Only the two cross terms remain. Graded commutativity in degree one gives the formula. This is an identity on a fixed ring, with the chosen c held fixed during the four substitutions.

Take x=X, y=−Y and C₀=1+X⁴(1+X). Although C₀−1 need not be a unit, apply the relation twice, first with c=2 and then with c=C₀/2. Both constants and their differences from one are units since X is nilpotent. All needed intermediate factors are units since Y is topologically nilpotent and X nilpotent. Now Y/C₀=Y and

    (1+C₀X)/(1+X)=1+X⁵=(1+X)⁵.

Thus {1+X⁵,1−Y}=0, so 5{1+X,1−Y}=0 exactly. This argument is internal to the ordinary ring. It does not assert a supported nullhomotopy or a particular coherent choice of primitive.

AP176 specializes to F₅[x,y]/(x²,xy,y²) with X↦x and Y↦3y. Its filtered Hodge projection of β₂₅α is ±(−384) dx∧dy, nonzero since −384≡1 modulo 5 and the two-form space is one-dimensional. This proves exact order 5. The same test excludes divisibility by 5 of β₂₅α in integral H², since the target is killed by 5. By the coefficient exact sequence the reduced degree-two product is therefore nonzero and also has order 5.

## What remains for the finite class

Put A=H¹_syn(R,Z₅(2)) and write red_m for reduction to coefficients modulo m. Since 5β₂₅α=0, choose η∈A satisfying red₂₅ η=5α. Its reduction modulo 5 vanishes, so η=5δ for some δ∈A. The class

    ε(α) = δ mod (5A + A[5])

is independent of choices: two choices satisfy 5(δ−δ′)∈25A, which is equivalent to δ−δ′∈5A+A[5]. Consequently

    ord(α)=5  iff ε(α)=0,     ord(α)=25  iff ε(α)≠0.

In particular α differs from a class killed by 5 by the reduction of an integral degree-one class. This quotient cannot be discarded just by bilinearity of the integral Kummer pairing. The balancing calculation interchanges two degree-one entries. Replacing the first by a degree-zero root of unity leaves no such Steinberg relation for the auxiliary units a and 1−a. In abstract coefficient triangles this ambiguity is real: for a complex with one zero-differential Z₅ in degree one and another summand Z₅ → Z₅ by 5 in degrees one and two, the classes (0,5) and (1,5) modulo 25 have the same nonzero integral Bockstein, but orders 5 and 25.

The local sources above and the mixed-symbol proof do not compute ε(α). The exact order of the original finite cup on R is unresolved here. At M=5 the nonzero finite class has order 5 already by coefficients. Passing to the derived overlap, adjoining the second splitting root, or taking a total moment trace changes the question.

A arithmetic check verified the interior binomial divisibilities, the residue of −384, and the unit constants for the two balancing steps. These checks supplement the symbolic proof.
