# P0 comparison on the actual Frey family

The fixed-fibre pairing investigation stops at round 171. The question here is whether one can bound the full metric error using the finite conditions on the very same lift. This is a local reconstruction using Brox 4ec0a090, arithmetic-hodge-extension/03 (AHE7) and /07 (AHE14). It does not establish a marked transfer or P0.

## Test for a proposed degree argument

Take AHE14's coprime gaps L,R with H=L+R and dyadic valuation at least four on the even gap. For an actual interior lift u put P=u/H, t=L/H. Hold P fixed while varying x. Define

    V_P(x) = log(K(x) K(1-x)) + P log x + (1-P) log(1-x).

The complete elliptic integral derivative gives x(1-x) times the derivative of log K(x) equal to (x-g(x))/2. The complementary factor gives (x-h(x))/2. Thus

    H t(1-t) V'_P(t) = u-H f(t).

By (14.1) the physical size for this lift is 4K(t)K(1-t)/(πH) times the absolute value of this last expression. The uniform test is a lower bound on K(t)K(1-t)|u-H f(t)| by c H^η for some fixed η>0 across all such lifts at large H. The logarithmic height correction can be absorbed by decreasing η.

The algebraic part alone has scaled derivative u-L. Both d_L and d_R divide it since d_L divides u,L and d_R divides H-u,R. Moreover it is a unit at each prime dividing H since rad(H) divides u and L is coprime to H. Hence |u-L| ≥ d_L d_R for H>1. This gives no control of cancellation against H(t-f(t)). In fact if d_L d_R ≥ 2H|t-f(t)| the full residual is at least d_L d_R/2. Any proposed proof relying on this triangle bound must also handle the opposite regime where the terms have opposite signs and comparable magnitudes. A product formula for u-L alone misses the period derivative.

## Decision

Test a new comparison first on k=1,2,3. AHE7 already gives s = -2 h_F + log rad_odd(abc) + O(1) there. A proof claiming uniform improvement from better real separation alone fails this test. Require an independently derived finite estimate and identify exactly where it would force polynomial radical growth. For k≥4 require a bound on the combined derivative above even in the cancellation regime. A result on fixed curves or density alone does not meet either uniform requirement. The marked operation and independent review remain separate obligations.
