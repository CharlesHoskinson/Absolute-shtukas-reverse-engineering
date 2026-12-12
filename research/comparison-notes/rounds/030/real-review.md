# Phase audit at three and infinity

I obtain the claimed bits 1 and 0 under [Phases](Phases.md)'s pinned hypotheses and the common Weil orientation fixed at seven. The real character filter alone does not decide the bit.

## Attainability

At either place choose the local Tate coordinates with A₂ represented by t and B₂ by −1. For the real model this convention follows from the affine coordinate sending the Tate roots t,−1,−t to 0,1,λ along the positive half-nome branch. The marked comparison matrix modulo two is therefore the swap J. Changing the sign of the uniformization multiplies the full matrix B by −1. Exactly one sign makes the lower right entry of JB equal to 1 modulo four, since that entry is odd. Then JB is in the full elliptic image of CB77. Precomposing the embedding with a lift of its inverse gives precisely J at every level. This also transports the marked radicals. One cannot change their phases independently after fixing the frame. With the common orientation, det J=−1 gives ζ=ω⁻¹. Over the reals the derivative scale is imaginary, so real conjugation on Tate parameters is u ↦ 1/conj(u). It acts by −1 on the positive vertical direction and by +1 on the toric direction, giving diag(−1,1) in the marked order.

## Leading terms

For a root e of the Legendre cubic G the tangent expression is

    f_e = ((x−e)²−G′(e))/(2y).

At the small cusp h leads with −4, λ with 16t, and D with ±8iₜ. On u=t^α for α=1/4,1/8 the leading x is −4u and 2y leads with Du. This gives f₀ and fλ leading with 16u/D, and f₁ leading with 8/D. At three the normalized inverse quartic offset 1 gives D/16=−iₜ in the residue field, hence D leads with +8iₜ. With i=−iₜ, the ratio fλ/(i f₀ f₁) leads with −1. Thus RA198's numerator for wλ leads with ω(−2iₜ)/√2 and the denominator with −2iₜ t^(1/8). No leading cancellation occurs at three.

For a toric root u, use X=u/(1−u)² and its logarithmic derivative u(1+u)/(1−u)³. Then f₁ leads with (8/D)(1+u²)/(1−u²), f₀ with (16/D)u/(1−u²), and fλ agrees to leading order with f₀. At u=ω these give 1,√2,√2, so the μ sign is positive. At u²=ω the first gives 1+√2, equal to (2+√2)/√2 in the RA198 denominator. This is nonzero also in characteristic three. Hence wμ leads with 1.

In A43's local logarithms at three the group order is 8 and the logs of ω and √2 are 1 and 2. The normalized t-unit of λ has residue 1, so ω/√2 has global ζ exponent 1. The offsets are (0,1,0). Negating the residue choice of √2 shifts the first offset by one and the second by four together. Both tuples give the same bit.

## Real phase and checks

At infinity the μ quartic offset 0 forces f₁(B₈) positive, selecting +8iₜ. The same asymptotics now use ω=exp(πi/4) and positive √2. The eighth roots have phases ω and 1. Continuation along 0<λ<1 keeps these phases since their eighth powers are finite positive and the chosen division branches are continuous. In particular wλ has global ζ exponent 7. A sixteenth root above it has conjugation exponent −14 modulo 16, independent of its sign. Thus 2 and 18 modulo 32 are both valid higher representatives. Changing the global sixteenth root to its ninth power leaves this even exponent unchanged modulo 16.

A replay using binary.py and A43 Tame found only offset pairs (1,0) at three and (3,0) at infinity modulo four in the swap frame. Both orientations 31,23 at three gave bit 1 for both tuples (0,1,0),(1,5,0). At infinity exponents 2 and 18 gave bit 0. The truncated exponent 26 also passes the character filter but gives bit 1, confirming why the eighth-root phase is needed.
