# Cost of recomputing the tensor charge after ramification

Local deduction from the definitions in [IR58](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3b5ce7ab0eca3781d19004a0b92bdab876ee5054/research/independent/60-residue-tensors.md), pending review. Work at good places using the same pulled-back models and omissions. For a finite extension B/F, compare IR58 (2) over F with the charge obtained by treating B as the new point field and recomputing (1). Use one common further field of definition for the t-plane W inside the GL-stable representation V. Set c=c_t(V) as in IR58.

At w over v of relative index r, the new residue functional is r times the old one after residue extension, by multiplication of the contact orders. If the old functional vanishes both modifications are trivial. Otherwise choose a lattice basis with the first coordinate detecting the old residue. The scalar extension of the old kernel multiplies this coordinate by a uniformizer to exponent r, while recomputation gives exponent b=1 if p does not divide r and 0 otherwise. All other basis vectors are unchanged.

In a further extension of local index h over w use primitive determinant coordinates P_I of W in the tensor basis. Let n_I count the total occurrences of the first vector in the t words. The charge for exponent a is

    L(a)=max_{P_I≠0}(ha n_I − val(P_I)).

This follows by restoring primitivity of the determinant after diagonal rescaling, as in IR58 following (5). Each contributing weight n_I is at most c by the weights of ∧^t V. Thus 0≤L(r)−L(b)≤hc(r−b). The loss is attainable for a line of pure first-coordinate tensors. Since r−b≤d_{w/v} by the tame and wild different bounds, summing and using discriminant transitivity gives

    0 ≤ R_m(P,W;F)−R_m(P,W;B) ≤ c (δ_B−δ_F).

Consequently R_m+cδ is nondecreasing under point-field extension, even though R_m itself can drop. This uses recomputation only in the second charge. Scalar extension alone preserves the original normalized charge exactly. The calculation treats arbitrary tensor powers simultaneously and does not rely on the scalar determinant inequality. No identification of the trace map with a tensor functor follows.
