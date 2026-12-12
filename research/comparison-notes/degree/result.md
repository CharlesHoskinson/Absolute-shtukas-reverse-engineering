# The exact cost of a rank-one logarithmic comparison

**Theorem.** Let positive coprime integers satisfy \(a+b=c\), put \(N=abc\), \(r=\operatorname{rad}(N)\), and let \(S\) be the primes dividing \(N\). With the metrics below, every nonzero integral map from the pulled-back logarithmic cotangent line to the line allowing one pole at each prime of \(S\) satisfies
\[
  \log c=\log r+\log\|T\|_\infty-\log [M:T(L)].
\]
The least possible operator norm is exactly \(c/r\), even when the map must come from an integral first jet. Thus an archimedean contraction fails in both requested examples. This obstruction concerns this particular comparison. It gives no disproof of an abc bound with a constant and exponent loss.

## Fixed geometry and proof

On \(\mathbf P^1_{\mathbf Z}\) with coordinates \([X:Z]\), write \(x=X/Z\) and mark \(D=0+1+\infty\). Set
\[
  L=[a:c]^*\Omega^1_{\mathbf P^1/\mathbf Z}(\log D),
  \qquad M=\mathcal O_{\operatorname{Spec}\mathbf Z}(S)=r^{-1}\mathbf Z.
\]
We take the reduced divisor on the base as an independent choice. In fact the scheme-theoretic pullback of \(D\) has equation \(abc\) up to sign. The model is relative over the integers, with the comparison supplied by an extra jet.

The section \(\eta=dx/(x(1-x))\) is a logarithmic generator near 0 and 1. In coordinate \(y=1/x\) it is \(y/(1-y)\) times \(dy/y\), with a simple zero as a logarithmic section at infinity. Thus identify the log line with \(\mathcal O(1)\) by sending \(\eta\) to \(Z\). Fix the metric \(\|s\|=|s(X,Z)|/\max(|X|,|Z|)\) and the usual absolute value on \(M\), for all triples. Primitivity gives an integral frame \(e\) of \(L\) in which \(X=ae, Z=ce\), so \(e=\eta/c\) on the rational fiber. In particular the primes dividing \(c\) cannot be ignored. We have
\[
  \|e\|=1/c,\qquad \|1/r\|=1/r.
\]
The degrees (negative log of frame norm) are therefore \(\log c\) and \(\log r\). Every nonzero integral map has \(T(e)=m/r\) for a unique nonzero integer \(m\). Its index is \(|m|\) and its norm is \(|m|c/r\), proving the formula and sharpness. Locally the index exponent is \(v_p(T(e))+1_{p\in S}\), including zeros at primes outside \(S\).

## Where multiplicity returns

Lift the point to \([a+ut:c+vt]\) over \(\mathbf Z[t]/t^2\). It remains primitive since reduction modulo a nilpotent ideal detects units locally. Evaluate on the rational tangent \(\partial_t\) and write \(h=cu-av\). Then
\[
 x'=h/c^2,\qquad T(\eta)=h/(ab),\qquad T(e)=h/N.
\]
All integers \(h\) occur by Bézout. Extension to \(M\) is equivalent to
\[
  N/r\mid h,\qquad N/r=\prod_{p\in S}p^{v_p(N)-1}.
\]
This is the exact multiplicity cost. An unrestricted integral jet can have \(h=1\) and need the full poles. A primitive comparison has \(|h|=N/r\), norm \(|h|/(ab)=c/r\). The constant lift gives zero and supplies no degree inequality.

For \(q=1+t\), the lift \([[a]_q:[c]_q]\) has coefficients \(u=\binom a2,v=\binom c2\) by summing monomials. Hence \(h=-N/2\), \(T(e)=-1/2\), index \(r/2\) and norm \(c/2\). Here \(2\mid r\) by parity. Only the prime 2 uses its allowed pole. Doubling removes that pole but changes the index to \(r\) and norm to \(c\).

Multiplying a nonzero comparison by any rational scalar changes the norm and index by the same absolute factor whenever the rescaled map remains integral into \(M\). For example multiplying the q comparison by \(2/r\) attains the optimum, while multiplying by \(2/c\) gives norm one but needs \(c\mid r\). A change of frame preserving the metric changes neither invariant. A fixed constant factor in the target metric changes the degree and log norm by opposite amounts.

## Falsification and exact checks

| Triple | r | N/r | q determinant | q index | q norm | minimum norm | minimizing (u,v) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 + 8 = 9 | 6 | 12 | −36 | 3 | 9/2 | 3/2 | (0,−12) |
| 3 + 125 = 128 | 30 | 1600 | −24000 | 15 | 64 | 64/15 | (2,−448) |

Even optimizing over all lifts fails to give norm at most one. For a stronger test, take \(a=1,b=2^{3^j}\) for \(j\ge1\). Each cubing increases \(v_3(2^{3^j}+1)\) by one, since for \(z\equiv-1\pmod3\), \(z^2-z+1\equiv3\pmod9\). Thus \(r\le 2c/3^j\) and even a fixed uniform bound on the norm is impossible.

The accompanying check.py verifies the table with integer and rational arithmetic and samples the divisibility criterion for determinants from −100 to 100. Run in this directory with

```sh
python3 -B check.py
```

## Next lemma and limit of this approach

For any fixed \(\epsilon>0\), existence for every triple of a nonzero comparison of norm at most \(C_\epsilon r^\epsilon\) is precisely \(c\le C_\epsilon r^{1+\epsilon}\), by the minimum formula. Assuming that estimate for an unspecified jet would be circular. A next lemma for a proposed enlargement is to compute the image of its allowed tangents under \(h\), including the metric of the tangent parameter. With unchanged metrics and the same two lines, any restriction of the jet family can only increase the minimum or force the zero map.
