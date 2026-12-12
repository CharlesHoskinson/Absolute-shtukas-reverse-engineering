# CP-IR57 — Finite calculation of every wild Frobenius cofiber

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs [IR55](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f3bcdeb37160cb094d38f19b143c85f8e8c29f02/research/independent/57-qwitt-euler.md) and [HQ1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a26553bc902baaeecc984869e18ca43cecc0be38/manuscript/47-higher-ramified-qwitt.md), [QL1–5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a26553bc902baaeecc984869e18ca43cecc0be38/manuscript/54-qwitt-refinement-and-limit.md), [CF1–3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a26553bc902baaeecc984869e18ca43cecc0be38/manuscript/56-frobenius-cofiber-realization.md). For the interval comparison see [IR56](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/894e4a131297e90bf900c44c476149ab7bbdfe2f/research/independent/58-qwitt-trace.md). [Proof](../research/independent/59-wild-smith.md) · [Verifier](../computations/CP-IR57/check_wild.py)

**BN-02, F0.7. Proved on the indicated q-Witt inputs, pending independent review.** Every elementary divisor of every additive Frobenius cofiber is computable by an eventually periodic recurrence on a fixed finite module depending on the local field alone. The key step is to bound the ordinary Witt sequences that can occur when a cyclotomic layer is removed. Infinitely many possible ghosts are represented by boundedly many blocks of shifted uniformizer powers, with denominators retained. This avoids treating the ordinary Witt quotient by a scalar as finite.

**Obstruction.** At gap $m$ and ramification index $p^m$ the count of positive exponents has examples with remainder of least period $m-1$, even with a comparison field of the same residue degree and different having constant normalized count. Hence universal exact stationarity in the cyclotomic direction is false. IR55 still gives exact stationarity after normalization in the *gap* for all fields.

Run `python3 -B computations/CP-IR57/check_wild.py` at the repository root with Python 3.12.14 and the standard library. The main test uses $\pi^e=p(1+u\pi)$ for $u=0,1$, taking just zero at $e=1$, gaps $1,\ldots,4$, $e p^j\le190$, $1\le e\le e_{\max}$ and $0\le j\le j_{\max}$. The tuples $(p,j_{\max},e_{\max})$ are $(2,4,17),(3,3,15),(5,2,13),(7,2,10)$. The extra tests use $\pi^8=2(1+\alpha\pi^2+\pi^7)$ for $\alpha=0,1$. Each pair in the output is a detected preperiod and period of generator tables in increasing order of $s$ from zero through $h-1$. The last dictionary gives positive exponents and multiplicities at level 60.

```text
948 tame and 488 wild direct comparisons
alpha 0 gap 1 cycles [(5, 1)] at 60 {1: 6052837899185946624}
alpha 0 gap 2 cycles [(7, 1), (6, 3)] at 60 {1: 2594073385365405696, 2: 4899916394579099648}
alpha 0 gap 3 cycles [(7, 1), (6, 3), (6, 3)] at 60 {1: 1152921504606846976, 2: 2017612633061982208, 3: 4899916394579099648}
alpha 0 gap 4 cycles [(8, 1), (6, 1), (6, 3), (6, 1)] at 60 {2: 1152921504606846976, 3: 2161727821137838080, 4: 4755801206503243776}
alpha 1 gap 1 cycles [(6, 1)] at 60 {1: 5764607523034234880}
alpha 1 gap 2 cycles [(7, 1), (6, 1)] at 60 {1: 1585267068834414592, 2: 5332261958806667264}
alpha 1 gap 3 cycles [(7, 1), (6, 1), (6, 2)] at 60 {1: 960767920505705814, 2: 1465171078771201365, 3: 5260204364768739328}
alpha 1 gap 4 cycles [(8, 1), (6, 1), (6, 1), (6, 1)] at 60 {1: 576460752303423488, 2: 864691128455135232, 3: 1405123083739594752, 4: 5224175567749775360}
```

The high-level dictionaries use the recurrence, with direct matrix comparisons only at the stated low levels. The alternating identity for the second field holds by Proposition 4. The recurrence addresses additive groups. It does not establish a geometric trace, a slope bound, or an arithmetic cup map.
