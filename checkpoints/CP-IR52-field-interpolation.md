# CP-IR52 — A short polynomial model for the trace-dual lattice

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct context [IR51](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1c52b0995273689db8e970bd763a5becdc761f72/research/independent/53-december-audit.md) and [IR47](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d9acfe0d67e2711ce7b89da2e9d44a4420f169bf/research/independent/49-logarithmic-lines.md). [Proof](../research/independent/54-field-interpolation.md) · [Exact check](../computations/CP-IR52/check_field_jets.py)

**BN-01, BN-02, BN-07 and BN-09, unconditional field arithmetic, pending independent review.** For a field of degree $d$, use $r=\max(1,\lceil\log_2d\rceil)$ integral generators. Every element of the codifferent has a simultaneous integral polynomial representative up to the **same** multiplier for all elements, with constant Taylor jet through order $s-1$. Its degree is at most $2(2s-1)r^2$ and its logarithmic coefficient size is bounded by the logarithmic house of the input plus $O(s r^2(1+\delta_F+\log(2d)))$. The representative is linear in the input and preserves integral congruences.

**Critical checks.** The coarea estimate in §3 bounds the product of relation minima with an exponent proportional to $d$, even when there are far more monomials. Nonzero tangent directions at one conjugate propagate to all $d$. There are $2d$ independent value and tangent tests. This gives a small Jacobian minor without an inverse Vandermonde bound. The multiplier can be algebraic. It belongs to the different, with the aggregate excess in (8).

Run `python3 -B computations/CP-IR52/check_field_jets.py` at the repository root. Python 3.12.14 with the standard library printed

```text
divided differences 2, determinant -4*a^3
trace-dual jets 20 orders 1 through 5, congruences 5
```

Here $a^4=2$, $\xi=(a+a^2,2a+a^2)$. The order $\mathbf Z[a]$ is maximal since the polynomial discriminant has no odd prime factors and the polynomial is Eisenstein at two. The trace-dual basis is $a^j/(4a^3)$ for $0\le j<4$. The checker works in the explicit integral polynomial quotient and compares every coefficient of each jet. It tests (5)–(6) on this example, with no numerical approximation.

1. Turn (2) into an arithmetic transport with uniform control of heights and relative ranks. The number of independent coefficients is not yet a permissible number of channels.
2. Use it with varying fields in the rational compact argument of IR51. Retain the single exceptional set requirement throughout.
