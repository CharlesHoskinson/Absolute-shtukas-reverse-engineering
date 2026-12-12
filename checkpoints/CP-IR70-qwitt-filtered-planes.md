# CP-IR70 — A fixed plane on every q-Witt ghost

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs include [IR55](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f3bcdeb37160cb094d38f19b143c85f8e8c29f02/research/independent/57-qwitt-euler.md), [IR62](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1f87609289ef9ff28688eef81bda7c64fc592f34/research/independent/64-qwitt-slopes.md) and [IR65](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c46a58929b3d37f29e7c954043a7795d39e271dd/research/independent/67-qwitt-planes.md). [Local proof](../research/independent/72-qwitt-filtered-planes.md) · [Global proof](../research/independent/72a-qwitt-prime-slopes.md) · [Verifier](../computations/CP-IR70/check_filtered.py)

**BN-01, BN-02, BN-09. Unconditional lattice calculation, pending review.** Embed the same $r$-plane in a fixed frame on every conductor. At $p^j$ the additional index vanishes precisely when the integral chart modulo $p^j$ descends to the prime base. There is an exact recursion including wild ramification. It has bounded state dimension as $j$ varies. Its projected lengths grow linearly with an eventually periodic remainder. The linear coefficient comes from the rational filtered Frobenius polygon. For an unramified line a formula in terms of the reductions of its coordinate span retains every depth.

**Global consequence.** With the Parseval metric the normalized degree equals $-h_2(W)-r\delta_F/2-\mathcal E_N(W)$. For a fixed plane of field of definition $E$, over any fixed $F$ containing $E$, and $N$ supported on exactly the primes up through $Y$ with arbitrary positive exponents, the last cost is

$$
 \mathcal E_N(W)=\beta(W)\log Y+O_{F,W}(1).
$$

Here $\beta$ is the mean distance $r-\dim(W^\sigma\cap W^\tau)$ of two independent conjugates. For lines it is $1-1/[E:\mathbf Q]$. A separate uniform lower estimate charges the field and the Plücker height explicitly. Neither calculation supplies the global moving-point upper bound for the marked line.

**Checks.** With Python 3.12.14 and the standard library, run `python3 -B computations/CP-IR70/check_filtered.py`. The direct calculation eliminates the images of actual ghost generators modulo $p^j$ in the ambient quotient. The second method only propagates the coefficient positions of the recursion. The tests include both totally and partially ramified fields, $p=2,3,5$, rank $1,2$ and stages through four with a size cap of 70 on the projected matrix width. The longer runs check the indicated recurrences on the displayed intervals. The general growth theorem and the prime sums rely on the proofs.

```text
1296 direct projected ghost vs fixed-size recursion tests
132 unramified line formulas, 1032 ramified, 516 wild
mixed example 0 [0, 4, 4, 8, 8, 10, 10, 12, 12, 14, 14, 16, 16, 18, 18, 20, 20, 22, 22, 24, 24, 26, 26, 28, 28]
mixed example 1 [0, 4, 4, 8, 8, 10, 10, 12, 12, 14, 14, 16, 16, 18, 18, 20, 20, 22, 22, 24, 24, 26, 26, 28, 28]
degree-four line [0, 4, 4, 8, 8, 12, 16, 16, 20, 24, 24, 28, 32, 32, 36, 40, 44, 44, 48, 52, 56, 56, 60, 64, 68, 68, 72, 76, 80, 80, 84, 88, 92, 92, 96, 100, 104, 104, 108, 112, 116]
```
