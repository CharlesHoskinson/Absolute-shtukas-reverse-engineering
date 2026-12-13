# A fixed-rank upper bound at every unramified depth

Local argument awaiting review for [IR75 question one](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/checkpoints/CP-IR75-diagonal-closure.md). Use [IR70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/72-qwitt-filtered-planes.md) (2),(4). The invariant is the extra index, with the same plane on every ghost. No change to the archimedean height is allowed.

Let K be unramified of degree f over ℚₚ. Write r,c for the rank and corank, both positive, n=r+c, m=min(r,c), D=min(n,fm), k=⌊D/m⌋. Define

    P(t) = D q(q−1)/2 + q b,      t = Dq + b,   0≤b<D.
    uₐ = am − P((a+1)m) + P(am).

Then at depth j, writing φ for Euler's totient,

    Eⱼ/f ≤ Σ_{a=1}^j φ(p^(j−a)) uₐ.                                  (1)

The bound is sharp simultaneously for j≤2k−1. It is sharp at **all** depths if m divides D or if n divides fr. In particular for j=2 the maximum divided by f is zero for f=1, pm for f=2 and (p−1)m + min(2m,max(r,c)) for f≥3. Beyond the stated ranges we claim only an upper bound.

## Duality

Let L be the ambient integral lattice, W the plane and σ Frobenius. Put B₀=L and Aₐ=Bₐ∩W. The next lattice is σ(Bₐ+p⁻¹Aₐ). Write sₐ for the length of Aₐ/A₀ over the integer ring. Saturation gives length ar for Bₐ/L. Its projected length modulo W is ar−sₐ.

The orthogonal plane in the dual frame has lattice p⁻ᵃ Bₐ* at step a. Indeed dualizing a step and multiplying by p gives the forms in Bₐ* integral to order p on Aₐ. This is pBₐ* + (Bₐ*∩W⊥), by extending a basis of Aₐ to Bₐ. Frobenius commutes with duality. The dual intersection before scaling is dual to the projected lattice, so the scaled dual intersection has length ac−(ar−sₐ) relative to its initial intersection. Thus both projected lengths agree. We can take r=m.

The K-span of the f conjugates of W has dimension at most D and is σ-stable. Recursion stays inside that span plus L, so Bₐ/L has at most D elementary divisors. Indeed it is a quotient of Bₐ intersected with this span by L intersected with the span.

## Measuring successive expansions

For a lattice B containing L let λᵢ be its pole orders, so B/L has summands of lengths λᵢ. Write

    Q(B) = Σᵢ λᵢ(λᵢ−1)/2 = Σ_{t≥1} length((B+p⁻ᵗL)/p⁻ᵗL).

The key inequality is Q(Bₐ₊₁)−Q(Bₐ) ≤ sₐ. Suppress σ since it preserves L. At threshold t the length increase is the length of

    Aₐ / (Aₐ ∩ (pBₐ + p^(1−t)L)).

The denominator contains pAₐ + (Aₐ∩p^(1−t)A₀). In elementary divisors of Aₐ/A₀ the resulting upper bound counts the lengths at least t. Summing gives the inequality.

Balancing D nonnegative integers with sum t minimizes their total triangular cost at P(t). Equivalently use x(x−1)≥2qx−q(q+1) for integral x. Hence

    Σ_{a=0}^h sₐ ≥ Q(Bₕ₊₁) ≥ P((h+1)m).

Since φ(p^(j−a)) decreases weakly with a, summation by parts gives (1). The [Lean file](../../formal/LayerCost.lean) verifies the integer cost and weighted comparison. The inequality applies to weighted sums. It does not compare each projected length to uₐ separately.

## Witnesses

One can work on a coordinate summand of dimension D. If the pole orders there are q or q+1, the key inequality for the next step is equality. For t≤q its denominator is pAₐ because pBₐ contains p^(1−t)L. For t=q+1 it is Aₐ∩p⁻ᑫL since pBₐ lies in that lattice. Larger thresholds contribute zero. Thus balanced lattices through step j+1 suffice.

Write D=km+b. Use b lines in disjoint blocks of size k+1 and m−b lines in blocks of size k. In a block of size l≤f choose a vector whose coordinates have independent residues over the prime field. Any l successive conjugates form an integral basis by the Moore determinant. The first l steps enlarge one new basis direction each time, so after l steps the lattice is p⁻¹ times its initial value and the pattern repeats. Within a block the pole orders at step a are the floor and ceiling of a/l. Across both block sizes they differ by at most one through a=2k, and forever when b=0. This proves the first two ranges.

If n divides fr, set g=gcd(n,m), l=n/g and h=m/g. Then l divides f. In each of g blocks of size l take a basis of successive conjugates built from a residue basis of the degree l subfield, lifted there. Frobenius permutes it cyclically. Take the coordinate plane in this basis selecting positions i with

    ⌊(i+1)h/l⌋ − ⌊ih/l⌋ = 1.

The number of selections on any interval of a consecutive positions is the floor or ceiling of ah/l by telescoping. These counts are precisely the pole orders after a steps. This proves all-depth equality. Dualize back if needed.

For levels with arbitrary exponents at unramified places in the sharp ranges and exponent one at ramified places, combine with [round 113](../113/FixedRanks.md) and IR70a (5). Local maximizers can be prescribed simultaneously by weak approximation on the Grassmannian. Indeed the local intersection index is constant on a sufficiently small chart congruence class since the order contains a fixed power of p times the ambient ghost lattice. The standard affine chart meets each such open set by density, and weak approximation applies to its coordinates. The same plane maximizes at every divisor of the level.

## A strict case and its exact correction

Take f=3, n=5, m=2 and j=4. The exact maximum of E₄/f is the right side of (1) **minus one**, for every p. Here is why the first failure of the mixed blocks is unavoidable.

Take r=2 by duality. Equality in (1) requires s₁=0 and s₁+s₂=1, since the weights at a=1,2 strictly exceed the following weights even for p=2. Let Wᵢ be the residual conjugates, indexed modulo three. The first condition makes them pairwise disjoint. Then B₂ is L enlarged by one pole along W₁+W₂. The second condition forces W₀∩(W₁+W₂) to have dimension one, so the three planes span the whole residue space.

The unique relation among the three planes has three nonzero components spanning lines Rᵢ in Wᵢ. Frobenius permutes the lines and each lies in the span of the other two. Now B₃ contains p⁻¹L and has second pole space R₁. Indeed adding p⁻¹A₂ fills the missing first pole and adds the second pole from R₀ before applying Frobenius. Likewise B₄ contains p⁻¹L and has second pole space W₁+R₂. There is no third pole at this step because R₁ misses W₀. The second pole space now contains R₀. Since B₄ contains p⁻¹L, one may correct a representative at the second pole by a first pole so it lies in W. Hence B₅ has a third pole. Its total length is ten, so it cannot have all five pole orders equal to two. This forces strict inequality in (1) by the final cumulative cost, with weight one.

The blocks of sizes two and three are balanced through step four. At step five their pole orders are 3,2,2,2,1. The cost exceeds the minimum by exactly one. Equality in each cost increment through that step follows from balance at its start. This proves the correction.

## All depths near the residue degree

There is a stronger conclusion in the range (f−1)m≤n<fm, f≥3. **The mixed blocks of sizes f−1 and f maximize at every depth.** This settles every unramified field with f≤3 by the earlier cases. Put l=fm−n. Replace P(am) throughout (1) by

    l P_{f−1}(a) + (m−l) P_f(a),

where the subscript gives the dimension in the definition of P. This includes the strict correction above.

Work over K itself after duality. Let Wᵢ=σⁱW for 0≤i<f. Project the kernel of the sum map from the external direct sum of all Wᵢ to its i-th summand, obtaining Rᵢ. All have the same dimension t by Frobenius. Put V=Σ Rᵢ and d=dim V. Every relation among the Wᵢ already lies in the external sum of the Rᵢ. Thus d=ft−dim ker(sum). The kernel has dimension at least l and at least t. In particular d≤(f−1)t. The value t need not be at least l if the kernel projects with a kernel of its own.

The lattice Bₐ∩V expands by at least t at each step, since V is stable and Aₐ∩V has rank at least t and is saturated there. Thus its length x relative to L∩V is at least at. The projection modulo V has length am−x. At each pole threshold the length for Bₐ is at least the sum for the intersection and projection: project the quotient by p⁻ʰL, and the corresponding quotient on V injects into the kernel. Therefore Q(Bₐ) dominates the two costs added together.

Put u=⌊a/(f−1)⌋, v=⌊a/f⌋, C(z)=z(z+1)/2. Apply the supporting line of slope u to the intersection and v to the quotient. The resulting bound is

    Q(Bₐ) ≥ v am − n C(v) + (u−v)at − d(C(u)−C(v)).

For the claimed mixed cost the final two terms use t=l, d=(f−1)l. If u=v the expressions coincide. Otherwise set H=(u+v+1)/2. Then (f−1)H≤a≤fH since u≥v+1. If t≥l use d≤(f−1)t to see that the excess divided by u−v is at least (t−l)(a−(f−1)H)≥0. If t≤l use d≤ft−l instead to get at least (t−l)(a−fH)≥0. This proves the improved cumulative bound without any general-position hypothesis.

For the block witness both the intersections and the recursion split as direct sums. Each block separately is balanced at every step and pays its exact cost increment, even when the combined lattice is unbalanced. Thus the weighted bound is attained.
