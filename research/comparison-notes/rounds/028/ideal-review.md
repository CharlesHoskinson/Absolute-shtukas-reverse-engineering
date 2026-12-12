# Audit of the indexed ideal and stopping precision

The conclusions in [Relations](Relations.md) and [Result](Result.md) hold under the cited Round 27 arithmetic and [Socle](Socle.md) inputs. I find no missing factor of two. A210 lines 78 and 105 identify the nonzero residual of the order-sixteen direction as the reduction of twice the rational sum after the sign torsion in Marks is removed. The order-sixteen dual boundary therefore evaluates to one half, independent of the overall pairing sign. Use the cup order of Relations below.

## Interpolation check

Write u=R₇(y₁)/R₃(y₁), T=R₇−uR₃. For a row W define W*=W−W(y₁)R₃/R₃(y₁). Then

    Q_W=W*(Y)−[W*(g)/T(g)]r,    r=T(Y).

All ratios are integral by the mod-eight table. T(g) has valuation two. An identity on K with error divisible by sixteen at g therefore gives an identity on Q modulo 4r, including exact equality when r=0. For D=η−S the error has valuation exactly three by Socle. Thus Q_D=−δr with δ≡2 modulo four.

Substituting X=hH′+(96/167)qZ′ in ξ_b=qZ′−X/2−η gives coefficients 119/167 and −h/2 for qZ′ and H′. Adding X gives 215/167 and h/2. This division takes place on integral local mark coefficients before evaluation. It never halves a congruence on U₄. Since Q_A=Q₇=0, adding the two identities yields

    3Q_η ≡ 2q Q_Z′ − δr mod 4r.

The C identity eliminates Q₄₃ in favor of Q₅ and gives 2Q_Z′ in I since 119q/167 has valuation one. Hence δr belongs to I and

    I=(2r,Q₅,Q_H′,2Q_Z′).

The exact choice of lifted evaluations affects the interpolation only by multiples of 4r. The precision claims in Relations use the evenness of R₃(g)/R₃(y₁) and the divisibility of R₃(Y)/R₃(y₁) by four, both supplied by Round 27.

## Stopping and a further check

The pivoted odd ideal is (r,Q₅,Q₁₇,Q₄₃)=(2^e). Doubling it gives a subideal of I. For finite e, level N=e+1≥5 suffices. Indeed the inclusion tests recover the g equation modulo sixteen. A y₁ error divisible by 2^N can be repaired by a multiple of 2^(N−2) on R₃, preserving g modulo sixteen and Y modulo 2^N. The resulting scalar error belongs to I since I contains 2^N. If e=4 then Q_Z′ is already divisible by 32, so m=0. This uses no additional digit of g.

One can also locate the first nonzero joint digit of Result relative to e. Use the basis y₁,y₀ of K with η(y₁)=4 and η(y₀)=0. Since η is the sum of odd rows on K, elementary row operations can replace R₃ by η. Eliminating its first column shows that the odd evaluations on y₀ generate exactly (2^e). In the notation of Result that ideal is

    (t,f,B,C)=(t,f,4z, (311/501)q z + (h/2)w).

Indeed B+C=(2q/3)z and B=(1/3+48/167)q z+(h/2)w. The mixed generator can have leading cancellation, so separating its two terms individually would require justification. In particular s≤e≤s+3 since B+C gives 4z up to a unit and B−C then gives 8w up to a unit. Thus s is finite exactly when e is finite. If e is known to be infinite all four evaluations vanish and m=0. An arbitrarily long finite string of zero digits alone cannot establish that branch.
