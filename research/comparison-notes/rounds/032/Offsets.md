# IR2c root changes and the marked local characters

Use [IR2a–b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md) and [IR2c](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/03-quadratic-primitive.md). Fix the embedding at each place, the actual word g over K, the global cyclotomic generators ζ₁₆ and ζ₈=ζ₁₆² and the marked coordinates. Write C=χ(g) and write χ_a for a binary Kummer value at g. All offsets below go **from old to new** by multiplying an eighth root by ζ₈ to the indicated exponent.

There are two distinct statements. Arbitrary provisional choices can be corrected by a formula for F alone. Once the marked inputs match, all remaining root changes cancel **pointwise** in F−t′v when the A210 trivializer moves with its witness. Neither assertion uses independent local characters as if they were one global character.

## An exact local conversion formula

For a monomial a let A=κ₈(a)(g) and x its root offset. Then A′=A+(C−1)x. For an ordered pair define

    T(a,b) = C y A′ − x B   mod 8,

where B is the **old** exponent of b and y its offset. This is bilinear on formal monomials when roots are extended multiplicatively. Use the IR2c list with 43 eliminated and keep the root of −1 equal to ζ₁₆. In particular require the product roots for μ and ν as in IR2c. They can for now be provisional. Write x_a for a base or induced offset. Then

    F_new(g) − F_old(g)
      = 4 T(μ z⁴,ν)
        + 16 [x_u χ₄₂ + x₄₂ χ_u + x_z χ₂]   mod 32.             (1)

Here x₄₂=x₂+x₃+x₇, x_(μ z⁴)=x_μ+4x_z and x_ν=6x₂+4x₅−x_u. For nonmultiplicative raw roots, first align each term with the monomial convention by the termwise rules below. If provisional is new, subtract (1) to recover old. No knowledge of how independently chosen auxiliary radicals embed globally is needed.

**Steinberg term.** For a+b=1 take the old h_j of IR2c. Every new system with the indicated product is

    h′_j = ζ₈^(n_j) h_(j+x),       Σ n_j = y mod 8.

Thus t′_j=t_(j+x)+C n_j−n_(Cj+A′). The weighted exponent σ=C Σ j t_j changes by −C x B + A′y, since C²=1 modulo eight. Adding the change in the pointwise product AB gives T(a,b). In particular an arbitrary redistribution of auxiliary signs preserving their product has exactly zero effect. Use this rule also for the inverse arguments with their actual ordered formal vectors.

**Swap term.** The change in AB is T(a,b)+T(b,a), again using C²=1. Both this rule and the previous one carry the outer multiplier four.

**M term.** The sixteenth root changes by ζ₁₆^(x+8j). Its contribution changes by 2(1−C⁻¹)x modulo 32, independent of j. With D=(C−1)/2+4χ₂ this is −4xD, since C²=1+8χ₂ modulo sixteen. The formal tensor rule would give 4T(a,−1·2⁴)=−4xD+16x₂χ_a. Subtract the spurious last term. Only M(z) has odd weight. The full tensor identity now gives 4T(μ z⁴,ν)+16[T(u,42)+T(z,2z)−x₂χ_z], exactly (1). If the formal −1 root was also shifted by x₀ while the cyclotomic generators stayed fixed, subtract in addition 4C x₀(4κ′₈(3)+4κ′₈(u)+κ′₈(z)) for the three M terms. The simplest implementation retains ζ₁₆ throughout.

The binary bracket in (1) is a scalar character for fixed global offsets. With independent provisional offsets it must be handled locally. In particular even if the first pair of roots is unchanged, changing only the 3-root and compensating the 17-root to preserve μ can change F by 16χ_u. There is no general license to discard this local term.

## Pointwise cancellation for the actual free choices

Retain Λ₈, M₈, h_−=i f₁(A₈) and √2. Translate the A210 32nd roots in the order 2,λ⁻¹,μ,3,5,7 by exponents

    (2a, 8b, 8c, d, e, f)

relative to the global ζ₃₂. In IR2c this gives x₂=2a, x_u=−4b from the inverse ζ₁₆Λ₁₆ convention, x_z even, x_μ=0 and x₄₂=2a+d+f. The 17-root must follow the product constraint. Thus x_(μ z⁴)=0 and x_ν=4(a+b+e) modulo eight. Formula (1) becomes

    ΔF = 16 [(a+b+e)χ_μ + (d+f)χ_u].                       (2)

For the same changes let V be the combination with coefficients a,b,c,d,e,f of the six A210 translation vectors for β, namely rows of AV[:,:,9] multiplied by 1,2,2,1,1,1. The untwisted action fixes each vector modulo 32 by A210. Hence Δβ=(ρ(g)−1)V since Kummer increments are (C−1) times the offsets. For X=2β the corresponding trivializer change is **+2V**. The doubled columns in absolute coordinates are

    a   16  0   0  0  16
    b    0  0   0  0  16
    c   16  0   0  0   0
    d    8  0  16  0   0
    e   16  0   0  0  16
    f    8  0  16  0   0

On H the entries of t′ at 0,2,4 are respectively zero modulo 32, χ_u modulo two and χ_μ modulo two by IR2b. Hence t′(g)2V is exactly (2). The rational characters β_i−t_i v also remain unchanged since t_i(g)2V=((ρ(g)−1)V)_i. This works at each embedding, even for unrelated free offsets at different places. For a change of trivializer by another invariant vector, separate independence or a common transported choice is still necessary. When split embeddings are obtained by conjugation, transport the primitive with the cocycle before applying these local changes.

## Scope and checks

Fix the actual marked signs and orientations or convert them explicitly. A change of ζ₁₆ as exponent generator is not merely a change of a radical. In the first target pair the required roots are M₈ h_− and the root of ν from IR2.5. Compute k_λ and C modulo sixteen before the two halvings. To calculate F with arbitrary temporary roots in one local orientation, use the same fixed generators for every exponent, enforce each product condition and use (1) with measured offsets. Formula (2) then permits choosing the remaining free A210 roots for convenience with the matching trivializer. A redistribution of the h_j signs cannot repair a wrong product. Using F+t′v instead of F−t′v fails the differential identity. The sign of the overall reciprocity convention is harmless only for the final order-two total.

Two global primitives for the same c differ by a scalar character of H. Its Artin sum at y′ is zero by global reciprocity, and the omitted places above 2,3 and infinity have y′ a 32nd power by IR2a. This argument covers a single global remainder. Arbitrary local additions need not cancel.

A offline Python check verified the Steinberg and swap differences and M congruence on all 32768 tuples of odd C modulo sixteen and A,B,x,y modulo eight. A second loop checked the six doubled A210 columns against t′ modulo 32 on all 16384 elliptic matrices modulo 32 with a odd, b even, c divisible by four and d=1 modulo four. The calculation uses only parity at entries 2,4 and divisibility at 0. It does not replace the full mod-256 row required for the unshifted evaluation.
