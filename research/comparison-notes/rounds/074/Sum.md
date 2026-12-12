# Uniform trace bound at the second coefficient digit

Local conditional deduction in the setting of [Digit](Digit.md) and [Window](../067/Window.md). For m≥3, one weight-two class on the joint quotient has block traces, modulo 25 on the test field, of the form

    tr_i=(a_i/5) Z,       5Z=0

with the same Z for every block. For m≥2 with only contacts ≥2 each trace vanishes. This is a necessary condition for every n≥2. The [Round 72 witness](../072/Hit.md) proves sharpness at n=2. We do not infer sharpness at larger n.

## Cyclotomic grouping

Evaluate T,H at the compatible Teichmüller roots, and let y,ξ lift an M-th root of a given parameter and a primitive M-th root of unity. Write v for the contact, so w(y)=v/M. For k prime to five, with S_k=Σ_{i=0}^{M−1} ξ^(ik),

    S_k=D_n E_k,      D_l=∏_{i=0}^{l−1} φ^(−i)(d),     D₀=1.

Indeed the factor Φ₅(ξ^(k·5^b)) is killed by θφ^(n−1−b) for 0≤b<n. Thus it is divisible by the corresponding inverse Frobenius translate of d. Also S_{5^a k}=φ^a(S_k). For a≥2 the factors φ^a(d),φ^(a−1)(d) have product of weight at least six modulo 25 by φ^i(d)=5−T^(M·5^i). All these terms disappear in the cokernel by the strict cutoff w>7/2. The constant term vanishes since 25 divides M. For all other indices j, S_j has weight at least one.

Write h=Σ h_j W^j. Group indices by their prime-to-five part k. Multiply each group's trace by k. If vk/M>5/2 both remaining terms vanish. Otherwise write R_l=d A_l after evaluation for the needed low equations in Digit. The term at k using k h_k=d A_k and the first division d²b ~ φ(b) gives

    y^(5k) D_{n−1} φ(E_k) φ(A_k).

The first equation is used modulo (25,d³), sufficient after multiplication by D_n. If m=3 and k>2M the equation is only needed modulo five. Its extra error is killed before division since 2+vk/M>7/2. If 5vk/M>5/2, the displayed term and the original term at 5k both vanish. Otherwise combine them by S_{5k}=φ(d) D_{n−1} φ(E_k) and replace φ(d) by five, with error of weight at least five. This yields

    y^(5k) D_{n−1} φ(E_k) R_{5k}.

## Iteration and boundary

After a divisions the expression before using the next equation is

    y^l D_{n−a} φ^a(E_k) φ(A_{l/5}),       l=5^a k.

For 2≤a≤n the coefficient l vanishes modulo 25. Hence the W equation replaces φ(A_{l/5}) by R_l modulo (25,d³). When a<n we can stop immediately if vl/M>5/2. Otherwise D_{n−a} contains d, and R_l=d A_l permits the next division. This effect on D follows from φ(D_b/d)=D_{b−1}. All uses of division are on the entire retained term in the additive cokernel.

For v≥2 only l≤5M/4 is required before the last step. For v=1 only l≤5M/2 is required there. In the latter range m=3 and 2M<l≤5M/2 allow only the equation modulo five. Choose a lift of R_l in I and discard the error **before** the next division, of weight at least 2+l/M>7/2. This is legitimate also in the combination at 5k. At l=2M the W equation still holds at precision 25 by its exponent l−1. For m≥4 or all contacts ≥2 the full required intermediate range is below the ordinary J threshold. The divided J bounds in Digit also apply throughout. Thus no step uses an uncontrolled high coefficient.

At a=n the pure y power has weight vk. Discard vk≥4 immediately. For vk=3 and k=3, m=3 one needs extra care at the boundary. Modulo five J=W^(3M), and the W equation at exponent 3M−1 gives φ(A_{3M/5}) in (5,d), enough for weight four. For m>3 the same reasoning applies. For vk=2 the full W equation and [Digit](Digit.md) give R_{kM} of weight at least two, so this term also dies. This includes v=2 with just two factors.

For vk=1 the result is y^M φ^n(E₁) R_M. Write R_M=d²V+5dL using the same V,L for each block, and y^M=(5−d)U_i. Division kills the d²V part since φ(y^M) has weight five. The other part becomes

    −5 φ(U_i φ^n(E₁)L) ~ −5(a_i/5) φ(L).

Here θ(U_i)=a_i/5 and θφ^n(E₁)=M/∏_{j=1}^n(5−5^(5^j))≡1 modulo five. A difference in (5,d) vanishes after Frobenius and multiplication by five by the same cutoff. This gives the assertion with Z represented by −5φ(L).
