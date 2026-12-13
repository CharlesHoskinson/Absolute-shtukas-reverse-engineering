# A height bound that charges only primes with large multiplicity

**Conditional deduction.** Assume [Brox IR44.2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1d7774d6b55f09e513425d81ee9520fd460ae668/research/independent/46-number-fields.md) over the rationals, including its real overlap metric, and the [product-of-valuations estimate](Valuations.md). The cited surface comparison remains subject to review. We change both the modulus budget and the partition in IR44.3. No abc height inequality is assumed.

Let a≤b and a+b=c be positive and primitive. Write H=log c, L=log H, W=log rad(abc), U=√W and S=√(W log W), with W sufficiently large. Put e_p=v_p(abc) and call p active when log e_p>U. Define
$$
 b_p=\log\min\{\lceil\sqrt W\rceil,\lceil\log p\rceil\},\quad
 E_n=\sum_{p\mid n} b_p(\log e_p-U)_+,\quad
 V_n=\sum_{p\mid n,\ \log e_p>U}\log p.
$$
In particular b₂=0. For every permutation x,y,n of the legs,
$$
 \boxed{L\le\sqrt{2(E_x+E_y)}+\sqrt{V_n\log W/2}+O(\sqrt W).} \tag{1}
$$
The constants are uniform. Large primes occurring to small powers can contribute to W but incur neither of the displayed charges. Summing and using concavity gives
$$
 L\le\sqrt{4(E_a+E_b+E_c)/3}+\sqrt{(V_a+V_b+V_c)\log W/6}+O(\sqrt W).
$$
This recovers IR44 (9) by bounding b_p≤(log W)/2+O(1/√W), V_total≤W and using Σ log e_p≤(8/3+o(1))W.

## A smaller modulus budget

Assume L>2U, the other case being immediate. For n=a,b,c use respectively z=c/b,c/a,−a/b. In IR44 notation A=log n+J=H+O(1), where J=−log|1−z| if |1−z|≤1/2 and zero otherwise. The primes of the other two legs support z. Take
$$
 d=\lceil\sqrt W\rceil,\quad T=V_n+10S,\quad
 α=T/A,\quad β=α\sqrt{(\log d)/T}.
$$
Use sufficiently close positive rational approximations, taking α from above, and pass to the limit in the inequalities without floors. With Q the product over p dividing n of p to the power floor(α e_p), write ν=log Q. Discard inactive primes entirely in the lower bound for ν. Their unrounded contribution is at most α W exp(U)=o(1), since H>exp(2U). Rounding active primes loses at most V_n. Thus
$$
 ν+αJ\ge T-V_n-o(1)=10S-o(1).
$$
In IR44 (3), K₀≤√(T log d)+O(√W)≤√(V_n log W/2)+O(√W). Indeed T/d=O(√W), the log 8 terms are negligible and √(S log W)=o(√W). This leaves room even when Q=1 and the real place pays for the modulus.

## Unequal boxes

Fix u≥U. With Δ=(α+β)/d use the labels θ_j=jΔ in [0,1/(2W exp u)]. For p dividing xy round θ_j v_p(z) to a nearest integer f_{jp}. If log e_p≤u then f_{jp}=0 and these primes together cost at most 1/2 in the sum of the error ranges weighted by log p. For each remaining prime partition the rounding errors into exp(b_p) equal intervals of the unit interval centered at zero, with consistent endpoint choices. Within one box their total weighted range is at most
$$
 \sum_{\log e_p>u,\ p\mid xy} (\log p)\exp(-b_p)
 \le \#\{p:\log e_p>U\}+W/\lceil\sqrt W\rceil=O(\sqrt W).
$$
The last estimate uses Σ log e_p=O(W). Denote a uniform upper bound including the inactive cost by D=O(√W), and put B(u)=Σ_{p|xy, log e_p>u} b_p. The largest box contains more than 1/(2W exp(u) Δ exp(B(u))) labels. Their arc guarantees the required circular separation.

For completeness, put w_j=∏p^{f_{jp}}, μ_j=log(w_j |z|^{−θ_j}), and let μ be the sum of the coordinate minima of f_{jp}−θ_j v_p(z), weighted by log p in the chosen box. Thus μ≤μ_j≤μ+D. Set G=K₀+(log d)/2+log 3, C=exp(μ+ν−G). For each label use the positive integer multiples λ of w_j with λ |z|^{−θ_j}≤ C exp(αJ). There are at least exp(ν+αJ−G−D)/2 such choices by the strict budget above. All are integral at primes dividing Q.

Group by residue modulo Q and, when close, by intervals of length C for the positive normalized coordinate. This gives at most 2Q exp(αJ) classes. At a fixed label two choices in the same class differ in normalized magnitude by at least Q exp(μ_j)>C, impossible also in the nonclose case. If d pairs share a class, the finite contribution of IR44 (2) is at least μ+ν. The real norm is ≤√(2d) C because the deviations from the mean are bounded by C and the discounted mean is at most C. In the nonclose case use the ordinary Euclidean norm directly. This contradicts IR44.2. Counting with at most d−1 pairs per class yields
$$
 \log(1/(α+β))\le u+B(u)+G+D+\log(8W).
$$

Put F=inf_{u≥U}(u+B(u)). Integrating B(u)≥F−u from U to F gives (F−U)²/2≤E_x+E_y. Since log(1/(α+β))=L−O(log W), this proves (1).

## A consequence for active primes and the Hodge estimate

If all active primes satisfy log p≤W^γ for fixed 0<γ<1/2, then V_total=O(W^{1/2+γ}) and b_p≤γ log W+O(1) there. Thus
$$
 L\le (\tfrac43\sqrt{2γ}+o(1))\sqrt{W\log W}.
$$
More strongly, if the active primes are at most W^K for fixed K>0, then
$$
 L\le (4\sqrt2/3+o(1))\sqrt{W\log\log W}.
$$
No condition on the size of inactive primes is needed. For the latter family the [low-dyadic AHE7 identity](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/03-stable-frey-cosets-and-galois-dispersion.md) therefore yields, on its fixed stable field,
$$
 2h_F+s\ge (9/32-o(1))\frac{(\log h_F)^2}{\log\log\log h_F}.
$$
Indeed 2h_F+s=W+O(1) and log h_F=L+O(1). If W≥L² the asserted bound follows immediately, otherwise log log W≤log log L+O(1). This is a growing additive improvement at the coefficient two. It does not give a fixed saving in that coefficient. The global comparison and independent review remain open.

## Rigidity at the original leading constant

Suppose along a sequence with W tending to infinity that L/S tends to 4/3+1/√6. On **each** leg n the following are necessary.
* W_n=log rad(n) is asymptotic to W/3 and log n is asymptotic to H.
* Under the probability weights log p/W_n on primes of n, the random variable e_p W_n/H converges to one in mean absolute deviation.
* For every fixed K, the primes with log p≤K S carry o(W) total log radical on that leg.

To prove this, all upper bounds in the average giving IR44 (9) must be attained to leading order. Strict concavity, or passage to subsequential limits of the bounded normalized triples, gives V_n/W→1/3, hence W_n/W→1/3, and (E_x+E_y)/S²→8/9 for every pair. In particular E_n/S²→4/9. Each of the three individual bounds must be tight, so for each pair F/S→4/3 in the integral argument above.

Fix 0<δ<1 and try T=(1−δ)W_n instead. If ν+αJ≥10S along a subsequence, the same counting proof would replace 1/√6 for this leg by √(1−δ)/√6. The margin permits rational approximation from above. Thus eventually ν+αJ<10S. As α is asymptotic to (1−δ)W_n/H, this forces J=o(H), hence log n is asymptotic to H. Since floor(v)≥v/2 for v≥1, the mass Σ e_p log p over α e_p≥1 is o(H). Taking δ sufficiently small for any fixed ε>0, the same holds where e_p W_n/H≥1+ε. The stated random variable has mean tending to one, and its positive excess above one has expectation at most ε+o(1). This proves convergence in mean absolute deviation.

Finally, the unused area in the integral bound is o(S²). In particular
$$
 \sum_{p\mid xy} b_p(\log e_p-F)_+=o(S²)
$$
for each pair. Put c₀=4/3+1/√6. For primes of any leg with e_p W_n/H≥1/2, log e_p≥(c₀−o(1))S. Including this leg in a pair shows that the sum of b_p over these primes is o(S). Those with log p≥W^{1/4} therefore number o(S/log W), so those among them with log p≤K S contribute o(W) to the log radical. Those below W^{1/4} contribute O(W^{1/4} W/S)=o(W) by the valuation product estimate. The remaining primes have negligible log radical by the mean deviation result.

This describes a necessary simultaneous concentration of log radical and height, under the stated inputs. It neither constructs nor rules out such a sequence.
