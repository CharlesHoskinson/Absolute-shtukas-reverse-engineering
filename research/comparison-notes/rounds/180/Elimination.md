# Rational elimination at a separated prime

This checks the local step of [round 179](../179/Local.md) on the rational columns of [round 178](../178/Determinant.md). It gives integral transformed rows, including for negative powers. It does not improve the global exponent.

Write x=z−1, e=v_p(x)>0 and assume dist(αe,ℤ)≥βe. Complete the ones row by the coordinate rows from the second onwards. By integral unimodular operations over ℤ localized at p on those remaining rows, the second covector has coordinates (a,b,0,…), with a=λ₁ and b a difference of minimum valuation, or zero if all differences vanish. Use v(0)=∞. Compare v(a)+αe with v(b). They differ by at least βe.

When the first is smaller use pivot q=a, sign σ=1 and block [[1,c],[0,1]] with c=b/a. Otherwise use q=b, σ=−1 and [[c,1],[1,0]] with c=a/b. Both have determinant of absolute value one and first row λ/q in the original frame after composition. We have v(c)≥σαe+βe, which can be negative.

Fix the other exponents and let m be the remaining degree. Index inputs by j with original adapted first exponent h_j=j or m−j respectively, outputs by first exponent i. The symmetric coefficient is
$$
 C_{ij}=\binom{m-j}{i-j}c^{i-j}\quad(j≤i),
$$
and zero otherwise. Put A_j=ceil(αh_j), τ_j=A_j−αh_j, B_i=ceil(βi).

Subtract the retained Taylor polynomials at 1 from the second rows in this frame. Each adapted input remainder is (T−1)^{A_j}g_j(T) for a Laurent polynomial integral at p. Indeed clear negative powers of T and divide by the monic factor. Since z is a unit, all Taylor coefficients of g_j at z are integral.

Multiply each truncated output series by (T−1)^{−A_i} modulo (T−z)^{B_i}. This is triangular with determinant x^{−A_i B_i}. The map on Taylor coefficients of g is now
$$
 K_{il,jt}=C_{ij}\binom{A_j-A_i}{l-t}x^{A_j-A_i-l+t}
 \quad(j≤i,\ t≤l<B_i).
$$
With w_{il}=e(βi−l−τ_i) we have v(K_{il,jt})≥w_{il}−w_{jt} by h_i−h_j=σ(i−j) and integrality of generalized binomials. Restrict to t<B_j. This square matrix is block lower triangular with identity diagonal. Its inverse has the same weight bound by the finite geometric series and telescoping along each product.

Apply that inverse to the rows. The retained coefficients now enter by the identity. Every other input has t≥B_j, hence w_{jt}≤0. Each output has w_{il}>−e. Multiplying each row by x therefore makes every entry integral. This proof uses neither fractional valuations nor an infinite tail expansion.

## Accounting for the row operations

Use D_k and r of round 178. The first frame is unimodular with prescribed first row. At z the change from the original frame A_z contributes βD_k(v(q)+v(det A_z)) log p up to o(D_k) to the log absolute row determinant. Division adds e log p times Σ A_i B_i over all blocks. This sum equals αβ times Σ I₁² for σ=1 or Σ I₁ I₂ for σ=−1 up to O(rk), hence respectively 2αβD_k or αβD_k up to O(rk). The inverse has determinant one and final multiplication costs O_input(rk). Thus the second change contributes in total
$$
 βD_k\big(\min(v(a)+αe,v(b))+αe+v(\det A_z)\big)\log p+o(D_k).
$$
All changes have entries bounded by exp(O_input(k)) in p-adic norm, including the inverse by the weight bound. The complementary minor cost for O(r) omitted rows is therefore o(D_k). This recovers the separated-prime term without a surviving loss.
