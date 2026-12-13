# Tensoring a grid with an arbitrary metrized space

Local proof for independent review. Use the rational norms and cyclic shift of [round 183](../183/Marked.md). This argument concerns tensor norms. For the different question of polynomial evaluation see [Polynomial.md](Polynomial.md).

## A cyclic similarity criterion

Let E,F be nonzero rational vector spaces with Euclidean metrics at infinity, and at finite places weighted maximum norms in local bases with rational valuation weights, standard outside finitely many primes. Use the Hilbert tensor norm and the weighted maximum tensor norm, induced subspace norms, quotient norms, and normalized negative log determinant degrees. Write μ for degree divided by rank and μ_max and μ_min for the largest subspace slope and smallest quotient slope.

Assume E admits a rational endomorphism S with irreducible characteristic polynomial of degree d=dim E, acting at each place by a similarity of ratio ρ_v. Assume S invertible. The product of the ratios is one by taking determinants. Then
$$
 \mu_{\max}(E\otimes F)=\mu(E)+\mu_{\max}(F),\qquad
 \mu_{\min}(E\otimes F)=\mu(E)+\mu_{\min}(F).
$$

For context, [Bost–Chen, Proposition 1.14, p. 16](https://arxiv.org/pdf/1203.0216v1#page=16) treats an absolutely irreducible automorphism action and gives the canonical filtration. For d>1 our cyclic action splits over a number field, and the local ratios need not equal one. We give the argument here without invoking that proposition. No priority claim.

**Proof.** Over a finite Galois extension, use extended absolute values with local degree weights divided by the field degree, counting complex embeddings with multiplicity. Determinant degrees are unchanged under scalar extension. The maximum slope is unchanged too. Indeed for any fixed field its largest-rank maximizing subspace exists by finiteness of bounded-height Plücker points and is unique by the subspace degree inequality in round 183. Over the extension it is Galois invariant since the norms are conjugate, so descends by row reduction. The same statements apply to the dual. For finite places one can further extend locally to clear all fractional weights. Intersection with the unit lattice then gives a saturated submodule, which extends to a lattice basis. This proves compatibility of induced and quotient norms with extension and with tensoring by a metrized line. Orthogonal bases give the corresponding archimedean facts.

Take the rational maximal-slope subspace W of largest rank in E⊗F. It is invariant under S⊗1, since that map acts by the same local similarities and hence preserves subspace degrees. Over a finite Galois splitting field write E as the sum of its eigenlines L_i. Polynomial spectral projectors give
$$
 W=\bigoplus_{i=1}^d L_i\otimes U_i
$$
after extension, for subspaces U_i of the extended F. These subspaces all have the same positive dimension r by transitivity on roots. No orthogonality of the eigenlines at finite places is asserted.

Order the lines arbitrarily. Put E_i=Σ_{j≤i}L_j, Q_i=E_i/E_{i-1}, W_i=W∩(E_i⊗F). There is a natural bijection
$$
 W_i/W_{i-1}\longrightarrow Q_i\otimes U_i.
$$
It is a contraction at every place. Indeed E_i⊗F projects contractively to Q_i⊗F by an adapted basis, and the image of W_i is Q_i⊗U_i with its induced target metric. Taking the quotient of W_i by the kernel preserves the inequality. Thus the degree of the source is at most that of the target. This is the step that accounts for nonorthogonal eigenlines, including at primes dividing d.

Summation yields
$$
 \deg W≤r\sum_i\deg Q_i+\sum_i\deg U_i
 ≤ r\deg E+dr\mu_{\max}(F).
$$
All degrees here are normalized. Since rank W=dr this proves the upper bound. Tensoring E with a maximizing subspace of F gives the reverse inequality. Apply the result to the dual spaces and the dual similarity, using duality between subspaces and quotients, to obtain the minimum formula.

## Consequence for the marked problem

Take E from round 183 with z=−a/b, c=a+b, and X^d−z irreducible. Such a d is available for every primitive positive triple with ab>1. Its slope is (log c)/d. The lemma shows every tensor power is semistable of slope n(log c)/d. For any rational metrized line T of primitive length L, a nonzero rational linear map
$$
 E^{\otimes n}\to T^{\otimes n}
$$
has product of operator norms at least $(c^{1/d}L)^n$, by passing to its quotient line. The n-fold power of the round 183 difference gives an upper bound $(\sqrt{a^{2/d}+b^{2/d}} L)^n$ for the minimum. The ratio of the two bases lies between 1 and √2. This also applies to the minimum among maps agreeing with the tensor power of the marked projection on the embedded AD relation, by using its scaled difference as the upper example.

The bound on a tensor operator does not automatically hold for its polynomial on repeated inputs. In particular a finite-place norm on polynomial values must be specified before making such an inference.
