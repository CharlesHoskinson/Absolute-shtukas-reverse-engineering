# CP-IR65 — Moving planes on the q-Witt stages

Independent all-lines experiment on `research/independent-all-bottlenecks` under [issue #20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20), [main pin a26553bc](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/commit/a26553bc902baaeecc984869e18ca43cecc0be38). Direct inputs [IR55](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f3bcdeb37160cb094d38f19b143c85f8e8c29f02/research/independent/57-qwitt-euler.md), [IR56](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/894e4a131297e90bf900c44c476149ab7bbdfe2f/research/independent/58-qwitt-trace.md), [IR58](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3b5ce7ab0eca3781d19004a0b92bdab876ee5054/research/independent/60-residue-tensors.md), [IR61](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f9579a495db340679c2b220e9ff7869ce4b3e4c5/research/independent/63-small-generators.md), [IR62](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1f87609289ef9ff28688eef81bda7c64fc592f34/research/independent/64-qwitt-slopes.md)–[IR64](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2369d9ad0643d674fef32db5aa43149876b96317/research/independent/66-qwitt-rank.md) and the finite ghost operations HQ1, QL1–5 at the main pin. [Lift and comparison](../research/independent/67-qwitt-planes.md) · [Products](../research/independent/67a-qwitt-divided.md) · [Verifier](../computations/CP-IR65/check_planes.py)

**F0.7, F0.7a, BN-01, BN-02, BN-09. Proved on these inputs, pending review.** Every Hermitian projective lattice and every saturated plane in it have functorial homogeneous lifts over the unmarked q-Witt order. We compute the degree, the two endpoint indices of an actual modification and the odd and even periodic Tor groups. Dividing by the weight multiplicity and field degree recovers exactly the modification charge. At fixed gap $a$ the odd length minus the even length, divided by the receiving rank, tends to $a$ in rank at least two, even at unramified places. On a line the difference vanishes. We also compute the minimal multiplicative and divided-power closures across levels for the indicated ordinary products. These split the conductor components. The divided coefficients retain the exact images of Frobenius.

**Comparison with the positive trace dual.** A rational-order-linear map from a lifted Hermitian line $C$ into the marked trace dual, nonzero at $m\mid N$, costs at least $(bN/m)\widehat{\deg}_F C-\delta_F-R$ in signed log norm. §9 bounds the extra cost of a pure map from both sides and determines it over $\mathbf Q$ when $m$ has at most one prime divisor greater than three. The required independently small relation-sensitive comparison is still open. No global inequality from the December papers enters these proofs.

**Checks.** Run `python3 -B computations/CP-IR65/check_planes.py` with the CP-IR55 and CP-IR62 verifiers present. Python 3.12.14 with the standard library printed

```text
410 homogeneous matrix triples, 166 unequal Tor lengths
1710 divided-power coefficient/Frobenius subgroup comparisons
(2, 2, 1, 1, 1, 1, 2) (12, 4)
(3, 1, 0, 0, 2, 1, 3) (97, 0)
9510 three-slice fourth moments
```

The first proof §8 and second proof §6 give the input ranges, matrix algorithms and limitations. The last test uses all $0,a,b$ distinct modulo each prime from 5 through 47, with coefficients $1,\rho,\rho^2$ for a primitive cube root $\rho$. The exact autocorrelations in $\mathbf Z[\rho]$ give fourth moment at least fifteen. The tests illustrate the formulas on these inputs.
