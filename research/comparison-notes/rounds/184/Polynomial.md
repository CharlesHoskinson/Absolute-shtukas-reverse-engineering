# Evaluation costs for homogeneous operations

Use the rational full grid E, shift S and target line T of [round 183](../183/Marked.md), including reducible grids. Put L=exp(−deg T). For any nonzero rational homogeneous polynomial P:E→T^{⊗n}, n≥1, define C(P) as the product of the local suprema of ‖P(v)‖/‖v‖^n over nonzero inputs. Two conventions matter.

* Geometric evaluation allows complex inputs at infinity and algebraic local extensions at finite places.
* Rational local evaluation uses real inputs and p-adic rational inputs.

All products are finite in the sense that almost all factors are one. Indeed away from finitely many primes the model is standard, a coefficient is a unit and the reduction is a nonzero polynomial of degree less than p.

## Every polynomial under geometric evaluation

If v_i are a rational basis, write H_i=∏_v‖v_i‖_v. For any nonzero monomial coefficient with exponents m_i in P(Σ X_i v_i) relative to the primitive target frame, one has
$$
 C(P)^{1/n}≥\frac{L}{d\prod_i H_i^{m_i/n}}. \tag{1}
$$
At each place use radii 1/‖v_i‖_v. Cauchy's coefficient bound on the complex polydisk costs d^n by the triangle inequality. At finite places the ultrametric triangle inequality costs one and the Gauss norm equals the supremum after extension. To see equality, scale variables to the unit polydisk, normalize a largest coefficient to a unit and avoid the zeros of the nonzero reduction over the algebraic closure of the residue field. Multiply and cancel the rational coefficient.

Take v_i=S^i(1,…,1) for 0≤i<d. Successive differences are nonzero multiples of successive coordinate vectors, giving a basis. By the similarity and product formula all have height
$$
 H_*=\frac{\sqrt{\sum_{i=0}^{d-1} a^{2(d-1-i)/d}b^{2i/d}}}{c}
 ≤\sqrt d\ c^{-1/d}.
$$
Indeed at primes of c the ones vector has norm |c|_p, and the product at primes of a is a^{(d−1)/d}. Thus
$$
 C(P)^{1/n}≥ L c^{1/d}/d^{3/2}.
$$
Alternatively the ordinary coordinate axes have height one and are orthogonal at infinity. Radii smaller by √d at infinity give C(P)^{1/n}≥L/√d. Both estimates hold for any filling of the marked relation and use no polarization factorial.

## A marked input under either convention

For a,b>1 embed the rational logarithmic relation by (x_a,x_b,…,x_b), repeating x_b. The omitted x_c is determined by additivity. This filling is a choice. Suppose P restricts on the relation to the nth power of its nonzero transverse projection, up to a nonzero rational scalar. It suffices that P be nonzero on the single input
$$
 (z^{-1},1,\ldots,1)=S(1,\ldots,1).
$$
It comes from x_a=−b/a, x_b=1, x_c=0 and has ℓ=1/a. These rates are in the rational span of AD2 and an integral multiple belongs to the lattice. Every nonzero rational output in T^{⊗n} has product norm L^n. Evaluating on this input and using the nth power of the optimal linear map as a competitor gives
$$
 L/H_*≤\inf_{P\ \mathrm{marked}} C(P)^{1/n}≤ L\sqrt{a^{2/d}+b^{2/d}}.
$$
For a=1 repeat x_a in the unused slots and take the second axis. For b=1 repeat x_b and take the first axis. These inputs have height one, giving lower bound L in the unit cases. No claim of a rational local bound for arbitrary fillings follows from this test.

Consequently, for the AD normalization, if d tends to infinity with log d=o(log c), the smallest normalized log cost for these marked operations is
$$
 \log c-\log R+\log η+o(\log c)
$$
uniformly in the polynomial degree n. This follows from the preceding inequalities and AD2a. In the geometric convention it holds for any linear filling with the first two coordinates fixed as x_a,x_b. Taking nonlinear powers alone cannot remove the AD deficit in that regime.

## Control distinguishing evaluation from tensor norm

In rank two the real difference coordinates are orthogonal on the dual, and the product of the finite and real operator norms of either scalar coordinate is √c by round 183. For even n,
$$
 P=(D_0D_1)^{n/2}u^{\otimes n}
$$
has geometric evaluation cost C(P)^{1/n}=L√(c/2). The finite norm is the product of the coordinate norms to their respective powers by the exact finite splitting. At infinity equal energy in the two orthogonal directions is optimal. This is strictly below the tensor lower bound L√c for an irreducible grid. It does not agree with the marked power in general. This example explains why the [tensor proof](Tensor.md) cannot simply be quoted for evaluation.
