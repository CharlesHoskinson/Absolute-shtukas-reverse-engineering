# Finite certificate for the prescribed extension

The implementation consists of [lift.py](lift.py), [odd.py](odd.py) and [full.py](full.py). The last script runs the construction and verifies its multiplication law directly. The binary search that found the tables can be replaced by the masks below.

## Actual global inputs

Use [IR2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md) for marked roots and the elliptic action. A tuple has matrix g mod 64 and coordinates t,l,m,n,u,w. The first four are κ₈(2), κ₃₂(λ⁻¹), κ₃₂(μ), κ₈(15). Choose roots over the specified √2, Λ₈ and M₈. Their law is addition twisted by det g. Reductions of t,l,m modulo 2,8,8 respectively are fixed by the matrix. The last two are binary with additive defects

    du = μ cup 15
    dw = λ cup 2 + 2 cup μ + (−714) cup 15.

Here a cup b means χ_a(g)χ_b(h). For x²−ay²=b choose square roots of x±y√a with product √b. The sign of the image of the plus root compared with the appropriate target has defect b cup a by composition. Adding χ_aχ_b pointwise reverses the order. Call the resulting cochain H(a,b). Every radicand is a unit outside S by its norm and its denominators. Take

    u = H(25585,15)                 using (x,y)=(160,1)
    w = H(−714,30)+H(−1,2)+χ_μχ₂   using (6/5,1/5) and (1,1).

The equality of defects uses λμ=714 in squareclasses. The three norm checks are 160²−25585=15, 6²+714=25·30 and 1²+1²=2. Thus the actual Galois group maps into the tuple group. Surjectivity is unnecessary.

## Reconstructing the tables

The normal section s uses g mod 32 with least nonnegative entries and t₀,l₀,m₀ given by the marked residues. Set n,u,w to zero. Use the IR1 order on matrices and the five generators printed in [the log source](full.py). Starting at zero, propagate along right generators and keep the first value at each matrix. The temporary vector z records XOR of the following bits along the path.

* Bits 0 through 4 indicate the generator.
* Bits 5 through 14 are the ordered pairs i≤j in lexicographic order on the four bits χ_λ,χ₋₁,χ₂,χ_μ. Use the first on the current matrix and the second on the generator.
* Bits 15 through 17 are the carries of t₀,l₀,m₀. For residue r of modulus d use (r(g)+det(g)r(h)−r(gh))/d mod two.
* Bits 18 through 21 in the odd calculation are the entry carries of the matrix product modulo 64 relative to the mod-32 section, in row order.

In each table apply the indicated mask by adding half the modulus times the parity of its intersection with z. The mod-sixteen vector uses ordinary dual propagation from the five generator values in lift.py and masks (0,98308,0,163844,0). Call the result B. Write X=(t−t₀)/2, L=(l−l₀)/8, M=(m−m₀)/8. The mod-sixteen reference is

    B + 8(X+L)e₁ + 8(t+n)e₂ + (8(X+M)+4n)e₃.

The 8t adjustment is forced by the pure sum and 8n cancels the effect of 4n in the third coordinate on that sum. The odd rows through precision 32 subtract the Kummer pieces l+4t and m+4t+4n before propagation. The precise recurrence in odd.py uses the preceding B with the middle adjustment at each generator. The masks are 1114116 and 0. To these table values add back the Kummer pieces and respectively 16(L+⌊g₂₁/32⌋) and 16u, where g₂₁ is the lower left entry with one-based indices.

For the three pure rows R propagate modulo 64 by adding the prescribed mod-32 value on the generator and R(D(g)−1)B(h). The defect depends only on B(h) modulo eight. Use masks (4,4,41088) and add (0,32u,32(X+w)). Recover V₀,V₄ by reduction and V₂ by subtracting the other four terms from the pure sum, halving and multiplying by 11 modulo 32.

## Why finitely many edges suffice

The tuple law is associative by the Kummer and binary cup laws. Its kernel N over the mod-32 matrix consists of four independent matrix shifts by 32, shifts by 2,8,8 in t,l,m, an unrestricted n and two signs. Left multiplication by N adds these shifts independently. Indeed the determinant is one modulo 32 and all first slots in the sign defects vanish. In the formula for the pair (V,P) of vector and pure rows, left shifts add exactly their identity-section outputs. The middle-coordinate recovery is additive on even residues modulo 64. In particular P uses the odd values multiplied by four, so their mod-32 representatives create no ambiguity.

Every element is k s(g) with k in N. The action on V and on the pure defects R(D−1) modulo 64 depends only on the matrix modulo 32. For the latter claim changing the matrix by 32 changes the fourth-power expansion by multiples of 128. Thus the checks at s(g) imply the same checks at k s(g) by the left-shift identity. The five lifted generators and ten generators of N generate the tuple group. The right edge test covers 32,768 times 15 products. Induction using the action law proves V(xy)=V(x)+D(x)V(y) on the entire group. The simultaneous pure law follows by the same induction since R(D−1) kills 32L modulo 64. The extra 32,768 perturbed products are regression tests. Removing either binary sign on a tested product changes the output.
