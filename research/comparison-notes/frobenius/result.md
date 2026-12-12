# Frobenius comparisons and the cost of a logarithmic pole

## Construction and theorem

Take the explicit enlargement \(X=\operatorname{Spec}R=\mathbb G_{m,\mathbb Z}\), with \(R=\mathbb Z[q,q^{-1}]\), \(t=q-1\), \(E=V(t)\), and \(\omega=dq/q\) relative to \(\mathbb Z\). For positive \(m\), let \(F_m(q)=q^m\), fixing the integers. These endomorphisms commute, and modulo each prime \(p\), \(F_p\) is absolute Frobenius. Put \([m]=(q^m-1)/(q-1)\).

Consider the free rank-one fractional differential module \(L_k=R e_k\) with \(e_k=t^k\omega\) for any integer \(k\). In particular \(L_{-1}=\Omega^1_{X/\mathbb Z}(\log E)\). On the rational line the ordinary pullback and its divided version give linearized comparisons
\[
 F_m^* L_k \longrightarrow L_k,\qquad
 1\otimes e_k\longmapsto m[m]^k e_k
 \quad\text{or}\quad [m]^k e_k,
\]
respectively, where rational coefficients may be necessary. Indeed \(F_m^*t=t[m]\) and \(F_m^*\omega=m\omega\). Division by \(m\) is a choice of normalization. Both systems satisfy the exact composition law since
\([mn]=[m]F_m([n])=[n]F_n([m])\).

For every \(k\ge0\) these are simultaneous integral injections of line bundles for all primes. For \(m=p\) the ordinary determinant divisor is \(V(p)+kV([p])\), and the divided one is \(kV([p])\). The horizontal divisor \(V([p])\) is irreducible by Eisenstein after translating by 1. It has no vertical component. Thus off these stated divisors the maps are isomorphisms. For \(k<0\) both maps have actual poles along \(V([p])\). In particular the factor \(p\) does not cancel the pole in the ordinary logarithmic comparison. The nonconstant integral example \(k=1\) with divided pullback has matrix \([p]\). Direct sums yield any finite positive rank, with determinant orders adding.

## Attempt to repair the logarithmic pole

**Proved obstruction.** Even for one fixed prime, no locally free full lattice \(M\) in a finite direct sum of these rational ordinary differential lines can admit the natural integral pullback while allowing a pole at \(E\). The same holds for divided pullback. Here all summands have the same rational basis convention \(\omega\), and the lattice is defined on all of \(X\).

Work over \(\overline{\mathbb Q}\). For each nonzero point \(z\) let \(h(z)\) be the least order among the coordinates of a local basis of \(M\) in the fixed rational frame. This is basis independent by invertibility over the local ring, and zero outside a finite set since two full lattices agree on a dense open curve. Pullback is étale there at every nonzero point, with scalar \(p\) or 1 a unit. Hence inclusion forces \(h(z^p)\ge h(z)\). A negative value at 1 propagates to every \(p^j\)-th root of unity, contradicting finiteness. This also excludes hiding the pole in an off-diagonal entry. In rank one a positive order at 1 forces a strict inequality somewhere on the same chain, so a horizontal defect is unavoidable. For all primes, no fixed finite set of horizontal exceptions suffices in that case, since the chains away from 1 are disjoint.

A different rational comparison can of course preserve the logarithmic frame by declaring its matrix to be 1. That changes natural pullback by \([p]/p\) on \(L_{-1}\). The obstruction specifies which comparison is fixed.

## Restriction to the integer section

The section \(q=1\) is fixed by every \(F_m\). For \(k\ge0\) the restricted ordinary and divided matrices are \(m^{k+1}\) and \(m^k\) on the free fiber \(L_k/tL_k\). For \(k>0\) the inclusion into ordinary differentials becomes zero on that fiber. Even \(\omega\) maps to zero in \(\Omega^1_{\mathbb Z/\mathbb Z}=0\). The surviving line records a normal direction. For \(k=-1\) formal evaluation of the ordinary rational matrix gives 1 over \(\mathbb Q\), but it fails to extend near \((p,t)\) because the horizontal prime \(([p])\) passes through it.

For any prime set \(S\), inverting all \([n]\) for \(S\)-smooth positive \(n\) gives a ring stable under \(F_p\) for \(p\in S\), by \(F_p([n])=[pn]/[p]\). Divided comparisons then become isomorphisms for those primes even for negative twists. The section ring becomes exactly \(\mathbb Z[S^{-1}]\) by evaluation and localization. Taking every prime gives \(\mathbb Q\). This repair removes the very finite places being measured.

## Reduced support test

Use the divided comparison on \(L_1\). On the section, the image for \(n\) has index \(n\). The factorization
\[
 [p^v]=\prod_{j=0}^{v-1}[p](q^{p^j})
\]
has distinct simple horizontal layers over characteristic zero, each contributing index \(p\) at 1. Thus the intersection with the integer section counts every layer. For coprime \(a+b=c\), take \(N=abc\) and \(r=\operatorname{rad}(N)\). The composite at \(N\) has index \(N/r\) inside the image at \(r\).

| Triple | Orders of N at 2, 3, 5 | r | N/r | c/rad(c) |
|---|---|---:|---:|---:|
| 1, 8, 9 | 3, 2, 0 | 6 | 12 | 3 |
| 3, 125, 128 | 7, 1, 3 | 30 | 1600 | 64 |

With the fixed real norm \(\|e_1\|=1\), the logarithm of the operator norm is also \(\log n\). The usual primitive sup height of \([a:c]\) is \(\log c\). The comparison at \(c\) reproduces it exactly, including the excess indices 3 and 64 above. Replacing the composite by one factor per prime discards information. The second triple already falsifies \(c\le r\). No bound with an arbitrary constant and exponent \(1+\epsilon\) is tested by that failure.

The accompanying check.py verified the polynomial composition identity for 64 ordered pairs and the displayed arithmetic by exact integer calculations. The general arguments above are independent of these checks.

**Next lemma to investigate.** For higher rank lattices with nonnegative orders at 1, classify the elementary divisors of the specialized comparison at \(p\) when horizontal defects lie over the \(p\)-power roots. A determinant calculation alone leaves open how much of the index one distinguished vector sees.
