# Exact eventual finite-level loss in the IR47 character blocks

Local deduction from [IR47 equations (8)–(10)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d9acfe0d67e2711ce7b89da2e9d44a4420f169bf/research/independent/49-logarithmic-lines.md), pending mathematical review. Take only the specified orthogonal sum of character lattices. The full trace-dual can be larger. For empty support the maximum equals δ_F. Otherwise let k_i be the positive multiplicities and w_i=log N𝔭_i/[F:Q]. Write B=Σ w_i k_i, g=gcd_i k_i, h=gcd(n,g), K=max k_i and w=min w_i.

At every n≥2 the gap below δ_F+R of the largest line degree is at most hB/(gn). It equals this quantity whenever

    n g² w > h B K.                                             (1)

Thus on levels coprime to the common multiplicity the eventual cost is B/(gn), improving on the j=1 cost by a factor g. For g=1 the j=1 choice is eventually optimal. This is also the maximal slope calculation for those prescribed blocks under the Plücker argument of IR47.

Indeed set l_i=k_i/g. Let r_i be the least **positive** residue of j k_i modulo n, using n at zero. Equation (9) makes the gap at j equal to Σ w_i r_i/n. All j modulo n occur. Choose j solving jg≡h modulo n. Then r_i≤h l_i, proving the upper bound. If the vectors r and l are proportional, r=t l with t a positive integer by primitivity. Every r_i is divisible by h and hence so is t, giving the matching lower bound for such vectors. Otherwise some l_b r_a−l_a r_b is a nonzero multiple of n. Order the indices so this is positive. Then r_a≥n/l_b≥ng/K and the gap is at least gw/K. Under (1) this exceeds the proposed minimum. No compactness or uniformity in the multiplicities is used.

For example k=(2,4) at any odd n>2 has j=(n+1)/2 giving r=(1,2), the componentwise smallest simultaneous residues compatible with this proportional choice. At n=3 the competing residues (2,1) may be cheaper for other weights. The sufficient condition ensures that such competitors cannot win. The [finite tests source](check.py) use integer weights as controls for the abstract optimization.

The [upstream checkpoint](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d9acfe0d67e2711ce7b89da2e9d44a4420f169bf/checkpoints/CP-IR47-logarithmic-lines.md) concerns the model for the degree h_{K_X+D}−δ_F−R. Optimizing the approximation to δ_F+R does not upper-bound the height. The global inequality remains independent.
