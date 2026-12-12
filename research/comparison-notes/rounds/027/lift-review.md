# Review of the finite compensation through 32

[Result](Result.md) passes on its stated synchronized-image, prescribed-class and local comparison inputs. I checked the coefficient maps in the induction, the extra reference digit, and the finite primal conclusion including infinity.

## Coefficient inclusion and choice of C

For n≥2 the sequence L/2^(n−1)→L/2^n→L/2 uses multiplication by two on the left. Its cohomology sequence gives a predecessor for every class with zero residual. No injectivity of that inclusion on H¹ is required. Compare the two integral multiplication sequences via identity on the left copy of L and multiplication by two on the middle copy. This gives δ_n(inc x)=δ_(n−1)(x) in integral H², locally as well as globally. Hence every predecessor of a locally integral class is locally integral. An integral local representative of x doubles to a representative of the inclusion, so both R and M double in the finite target. The reverse transition, reduction rather than inclusion, multiplies the connecting map by two and would not justify the same induction.

The equal-precision cases of [AP146](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/85-strict-termination-and-all-synchronization.md) give residual dimensions 9,9,8,7 at n=2,3,4,5. At four the omitted norm coordinate is c₂. At five the two surviving norm coordinates are c₃,c₄. With the five torsion residuals, the columns y₁,g,Y therefore suffice at level four, and only y₁,Y are needed besides torsion at five. The predecessor handles the rest, including classes of residual zero which are not reductions of global integral classes.

In [Digits](Digits.md) the c₄,c₁ columns divided by four give R₃,R₇ columns (1,0),(0,1) modulo two and M columns (1,1,0),(0,0,1). Torsion changes do not affect these, and changing a synchronized representative by an inclusion from U₂ changes neither divided parity. Lift the g column arbitrarily from precision sixteen, retaining its divisible-by-four coordinates, and use the actual integral y₁ column. The two-by-two divided matrix is invertible over ℤ₂. The resulting C enforces the equations for y₁ exactly and g modulo sixteen. Only C modulo two is needed on Y at level five because that column is divisible by sixteen. This construction proves existence without assuming a global lift of g to level five.

## Independent check of the digit

The reference in [A243 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md) has squareclasses (1,1,2,2,2) on the local frame. On V=Y/4 the three pure binary contractions are therefore α₀,α₄,2α_Σ, and the first odd residual is 2δ₁, in multiplicative notation. Applying CB76 to V and dividing the pairings by four evaluates Y after division by sixteen. In the η row dropping the odd reference term would lose (2,10)₂=1. The H′ reference contributes (2,−5)₂=1 as well. Their cancellation in H′−η alone does not establish the two individual rows.

I reran the pinned A45 necessary system using an existing NumPy environment in a capped scope. The default system interpreter lacked NumPy. The replay gave 32768 vertices, no reference contradictions, rank 26 and 512 assignments. I extracted each radical directly from the seven-bit masks and calculated the Hilbert bit in the basis (−1,2,5) by the bilinear form xx′+yz′+zy′. For the odd bits I removed each valuation with the respective leading half-nome 6/215, 215/1536 or 119/3440 and used Euler's criterion on the residue. This recomputation used neither the wrapper's Hilbert function nor its local-character lookup for these output rows.

| M/16 | R/16 in order 3,5,7,17,43 | Count |
|---|---|---:|
| 000 | 00000 | 128 |
| 110 | 10000 | 128 |
| 001 | 00110 | 128 |
| 111 | 10110 | 128 |

Both unknown binary values give the desired compensation. These counts verify a necessary-system identity only. The existence and localization of the prescribed integral Y remain the upstream inputs.

## Finite primal meaning

At a finite place, put m=2^n. The perfect finite local cup pairing identifies the annihilator of the integral dual image with the reductions of primal integral torsion. Indeed those torsion reductions pair trivially by the integral trace. The quotient by the integral dual image has size |H²(L)[m]| by the coefficient sequence. By local duality this equals the size of H⁰(V_T/T)/m, where V_T=T[1/2]. The invariant sequence identifies the latter with primal H¹ torsion modulo m, since the image of rational invariants is divisible. This proves equality by counting. At infinity the integral elliptic conjugation splits into signs using (1±c)/2. Thus L has three positive and two negative lines and T has the opposite signs. Each finite H¹ has size 2⁵. The integral dual and primal images have sizes 2² and 2³, respectively, and pair trivially since H²(ℝ,ℤ₂(1))=0. They are exact annihilators in the modified pairing.

In the summed finite local groups let G be the image of global dual localization and J the product of integral local dual images. Then G∩J is precisely localization of U_n. Finite Poitou–Tate identifies G^⊥ with global primal localization. Character extension for finite groups gives (G∩J)^⊥=G^⊥+J^⊥. Thus subtracting local primal torsion reductions makes each compensated tuple a global primal localization. Its components still lift locally to integral classes. Reducing a level-five solution gives compatible lower ones. This argument neither puts the global solution in integral H¹ nor proves that the same compensation works beyond 32.
