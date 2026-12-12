# One Steinberg pair suffices for the repeated μ term

Use the conventions of [Split](../029/Split.md). Write M=κ₄(119/215), A=κ₄(21). Capitals for Kummer cochains take values in the quartic twist. Products of two twists are constant modulo four. Use coherent roots, so products and inverses of rational parameters below give sums and negatives on cochains. All identities are in inhomogeneous cochains with d f(g,h)=g f(h)−f(gh)+f(g).

## A square change of the repeated slot

The useful rational identities are

    x = 430/343 = 70·43/7⁴,
    B₀ = 14620/16807 = μ x²,
    1−B₀ = (9/7)⁴/21.

Indeed 14620+2187=16807. Write B=M+2X with X=κ₄(x), so κ₄(1−B₀)=−A. Fix one Steinberg cochain S with dS=B∪κ₄(1−B₀)=−B∪A. For example use the construction in the companion Steinberg calculation with the fourth root of 1−B₀ chosen as (9/7)/21^(1/4) and B₀^(1/4)=μ^(1/4)√x. In the opposite cup order replace a primitive S' by −S' minus the pointwise product of the two inputs. Every rational parameter here is supported on the original S of places.

Put J(g)=B(g)X(g) with constant coefficients. The shuffle identity dJ=−B∪X−X∪B implies

    M∪M = B∪B + 2dJ,
    H = B∪S + 2J∪A,            dH = M∪M∪A.

Thus the repeated-slot calculation avoids a primitive of M∪A. The tempting half-square for M alone fails. Its square reduces at seven to the nonzero binary symbol (μ,−1) since the valuation is odd and −1 is nonsquare. The integral identity d(g ↦ M(g)²)=−2M∪M only handles twice the square.

For the compact formula write E=E₀+3M∪A for the contracted global obstruction, d f₀=E₀, V=U−loc f₀. Then dV=3M∪A locally. The desired trace in Kummer-first order is

    Σ_v inv_v [ M∪V_v + 3H_v ].

Indeed taking any f with df=M∪A the difference from M∪(V_v−3f_v) is the localization of the global two-cocycle 3(H+M∪f). Reciprocity kills its sum. This version needs all places, since individual terms need not vanish where M is exact. The usual harmless overall sign still applies.

## A direct primitive with two extra binary radicals

One can also keep just the four CB108 places. Write χ for the cyclotomic character and χ_u for binary Kummer characters. For a,b with α in Q(√a) of norm b, take

    g√α / √α = (−1)^h(g) (√b/α)^χ_a(g).

Here the exponent on −1 means h(g) in F₂. If χ_a(g)=1 then g(√b/α)=(−1)^χ_b(g) α/√b. If it is zero the fraction stays uninverted with the same sign. Multiplying the formulas shows dh=χ_b∪χ_a in both cases. Use

    h₁  from  α=8+√21,    a=21,   b=43,
    h₂  from  α=7+√(−21), a=−21,  b=70.

Both norms and discriminants are supported on the allowed primes, so the auxiliary radicals introduce no other ramification. Define a constant-valued quartic one-cochain

    r(g)=χ(g) κ₄(70)(g).

Then dr(g,h)=χ(g)(1−χ(h))κ₄(70)(g)=2χ_70(g)χ_{−1}(h). Consequently

    L=2h₁+2h₂+r,                dL=2X∪A,
    f=−S−L,                     df=M∪A.

Indeed χ_x=χ_43+χ_70 and χ_{−21}=χ_{−1}+χ_21. This gives an explicit alternative to the triple shuffle. With the same f₀ the four local characters to evaluate are

    q_v = V_v + 3(S_v+L_v),    v=5,7,17,43.

The signs follow from E=E₀+3M∪A. This retains the original scalar obstruction normalization. Any change of cochain sections in E must also be applied to U. The residual primitive f₀ and the numerical digit remain open here.

The rational identities were checked by exact fractions and the formula for dr by all 64 choices of the two cyclotomic signs and two quartic Kummer inputs. The cochain proof above uses one actual Steinberg primitive as input and does not assume a primitive on the rational division tower.
