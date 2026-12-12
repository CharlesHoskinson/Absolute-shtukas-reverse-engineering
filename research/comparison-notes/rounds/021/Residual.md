# Primitive residual of the weight-four rows

Let u=(a,b,−c) with positive coprime a+b=c. Fix an odd p dividing abc, write r for the isolated label with p dividing u_r, and use the same label at all three small cusps. Put d=ord_p(u_r). Use the hypotheses of [Uniform](../020/Uniform.md) and the indexed lattice with basis g_a,g_b,g_c of [Result](../020/Result.md). The two marks are η=Σg_i and v=Σu_i g_i. For cyclic (s,j,k) write ξ_s=g_j−g_k. Adding any multiple of η to ξ_s includes the alternating adjustment in [Joint](../020/Joint.md).

Divide each commutator row by its content on the indexed lattice. Then in the free quotient of the three-row target by the saturated image of the marks the exact divisibility exponent of ξ_s is

    3d+1 + ord_p(3u_s).

On the original commutator rows add pd+ord_p(d) to this exponent. The corresponding values for ξ_s/u_s omit ord_p(u_s), and those for ξ_s/(3u_s) omit ord_p(3u_s). The last representative has unit value under the primitive source annihilator up to sign. These are rational evaluations when the representatives have denominators.

## Calculation

Order the depths e₁<e₂<e₃. Write ν=ord_p, h=ν(252), and b_i=e_i+ν(e_i)−1. For the moving labels j,k complementary to r, set ξ=g_j−g_k and κ=2g_r−g_j−g_k. Before the row factor 8e_i/log_p(1+p), the three outputs at depth e are

    ξ ↦ ±16F,    η ↦ −252H,    κ ↦ 264H−384K,

where F,H,K have exact orders e,2e,4e by Uniform. The inverse basis formulas g_r=(η+κ)/3 and g_j,g_k=(2η−κ±3ξ)/6 show the row content has order exactly b_i. Indeed all even-series coefficients in η,κ are divisible by three and ξ already attains the minimum.

Let N be the matrix after dividing row i by p^b_i. Its determinant on the indexed basis has order

    3e₁+e₂+h.

The determinant on ξ,η,κ has the unique minimum series product K₁H₂F₃ with the additional coefficient order ν(16·252·384). Returning to the indexed basis removes ν(6), exactly canceling ν(384) for odd p. This division is in the field.

On each normalized row η has order e_i+h and v has order zero since

    v=((u_j−u_k)ξ+u_r κ)/2

and u_j−u_k is a unit. Thus each marked minor on i<j has exact order e_i+h. The primitive annihilator of Nη,Nv is their cross product divided by p^(e₁+h). Evaluated on Nx it gives, up to a unit,

    p^(2e₁+e₂) det[η,v,x].

The source determinant is primitive since u_j−u_k is a unit. On ξ_s its value is 3u_s. In particular at three a cyclic difference divided only by u_s still costs one factor of three. The sum-zero lattice can lose this factor even though the full indexed lattice has primitive marks.

More generally, scaling normalized rows by factors of orders t_i gives the exponent on x

    3e₁+e₂ + Σ t_i − min_{i<j}(e_i+t_i+t_j) + ν(det[η,v,x]).

For e=(d,d+1,pd) and raw rows t_i=b_i, b₃=pd+ν(d) exceeds b₁ and b₂ since ν(d+1)≤d. The minimum is on rows 1,2. This proves both stated formulas and permits further nonzero scalar weights.

## Checks and limits

For 1+8=9 at three, d=2 and s=a give normalized and raw exponents 8 and 14. For 3+125=128 at three, d=1 and s=a give 6 and 9. AT-1 at five with s=a gives 4 and 9, recovering Joint before row division. A exact rational check on leading monomials F=t,H=t²,K=t⁴ verified 756 cases over p=3,5,7,11,23,43, d=1 through 7, all isolated and selected indices, both row conventions. The order argument proves stability under the higher terms.

These formulas use the direct target. A joint compression needs an integral left inverse or a fresh lattice calculation. At three the mixed coefficients of every binary cube vanish modulo three, so three such cubes in a rank-two top cannot have a left inverse there. Also a fixed isolated index unrelated to the matching prime can violate the unit condition on u_j−u_k. No global metric or supported integral representative is assumed.
