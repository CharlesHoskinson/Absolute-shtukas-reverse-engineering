# Exact finite derived costs, including the original row precision

Use [the exterior comparison](Result.md) and write m for the r-adic precision. Work over the root DVR O with the p-flat chart and strict algebra as in AP181. Let C(m) denote the derived reduction of C_q modulo r^m. It is a complex over A/(r^m). Write E=E(q), and let T=D if q=1 and T=E(q−1) otherwise.

**Claim.** The exact ambient annihilator in the derived category, written as an ideal before taking the quotient, is

    (r^min(E,m), f r^min(D,m)).

The exact scalar annihilator in the derived category over O/(r^m) after forgetting the ambient action is (r^min(T,m)). The same scalar ideal kills all cohomology and is sharp. These are assertions about the ordinary relative complex with derived reduction. In particular one must retain the negative Tor terms.

## Proof

All upper bounds descend by derived scalar extension from the chain homotopies, together with the modulus. Derived reduction of the underlying O-complex agrees with forgetting the reduced ambient action, since A is O-flat. For any complex Z in use here, the cone of r^m gives natural injections

    H^i(Z)/r^m H^i(Z) → H^i(Z ⊗^L_O O/(r^m)).

A module H with exact r-exponent a has exact exponent min(a,m) after quotient by r^m. Indeed if r^d H lies in r^m H for d<min(a,m), iteration puts r^d H in arbitrarily high powers, hence zero. Apply this to the original cohomology from [the cohomology calculation](Cohomology.md) to get the scalar lower bound T truncated at m.

To see the ambient bound, first use H^(−q)(C_q). Projection on the j=q coordinate maps it onto r^((q−1)D) A/(r^(qD)), freely generated over A/(r^D), by the f-regularity argument and the exhibited cycle. Hence the injection forces an annihilator to belong to (r^min(D,m)). Next restrict the reduced complex in the derived sense to S/(r^m), S=A/(f). This agrees with first doing the derived restriction to S and then deriving reduction modulo r^m, since S is O-flat. The bottom cycles of the restricted complex project onto exactly

    r^(qD−E) S/(r^(qD))

in the j=q coordinate. Inclusion follows because r^E kills that cohomology, with no incoming boundaries. Equality follows from the explicit cycle in Result.md. The same injection now forces membership in (f,r^min(E,m)). Intersect the two ideals by regularity of f modulo powers of r. This proves the claim.

## Consequences

At the original row precision p^n, m=Mn=N. For q≥2 we have E≥N, so even after derived reduction there is no nonzero scalar annihilator in the ambient category over the reduced base. For q≥3 the scalar statement also holds after forgetting to O/(p^n). At q=2 the latter cost is min(v,n) in integer p-exponents. Thus the row M=25, v=1, q=2 at precision 25 gives a direct separation. Multiplication by 5 kills the underlying base complex up to homotopy in the derived category. It still acts nontrivially on the ambient object. At depth M=5 the precision is 5 and both scalar costs truncate to one for every positive q.

This obstruction applies to any construction requiring a specified scalar to kill the comparison cone in that category. It is not an obstruction to an arbitrary trace on a particular supported class. The [proper two-chart calculation](Comparison.md) is a different functor on the ordinary structure sheaves.
