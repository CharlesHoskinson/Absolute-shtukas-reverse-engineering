# A candidate 4/3 bound for primitive triples

Local proof for independent review. This combines the [local jet estimate](Local.md), the [rational determinant construction](../178/Determinant.md), the [unequal-box argument](../177/Adaptive.md) and [Pasten's valuation inputs](../177/Valuations.md). It does not use IR44.2. The geometric semistability argument comes from [Brox IR42](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/44-two-modifications.md) and the rational counting method from [IR43](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/45-general-height.md) and [IR44](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1d7774d6b55f09e513425d81ee9520fd460ae668/research/independent/46-number-fields.md).

For coprime a≤b with a+b=c put H=log c, L=log H, W=log rad(abc), U=√W and S=√(W log W). We claim as W tends to infinity
$$
                   L\le (4/3+o(1))S.
$$
We may assume L>2U. For each modulus leg n=a,b,c take respectively z=c/b,c/a,−a/b. The rational height is H. At finite close places the depths e=v_p(1−z)>0 are the multiplicities in n. Let J denote the close real contribution as in the local estimate, so A=log n+J=H+O(1).

## A common choice before the counting argument

For t≥0 define the increasing right-continuous function
$$
             F(t)=tJ+\sum_{p^e\parallel n}\lfloor te\rfloor\log p.
$$
It lies between tA−W and tA. Let t₀ be the first point with F(t₀)≥S. Then S≤t₀ A≤W+S, and by the left limit
$$
 t₀J+\tfrac12\sum_{t₀e\ge2}t₀ e\log p\le S.
$$
Indeed immediately before t₀ each such floor is at least t₀e/2, including at an integer jump.

Take a rational ρ between W^{-1/3} and 2W^{-1/3}. We will choose α in (t₀,2t₀) and β=ρα. For any prime with y=t₀e<2, the exceptional event for t in this interval is dist(te,ℤ)<ρte. Since ρ<1/4 for large W, zero cannot be the nearby integer. There are at most five possible positive integers. In the variable t/t₀ each cuts out an interval of length at most 4ρ, since |te−j|<2ρy. Thus uniform t has exceptional probability at most 20ρ. The mean of
$$
 \sum_{y<2,\ \operatorname{dist}(te,\mathbf Z)<ρ te} te\log p
$$
is at most 40ρ t₀ A. The bound with 80 in place of 40 holds at a rational α, by averaging and avoiding the finitely many endpoints. All choices are made independently of the later coefficients. With R as in the local estimate,
$$
 F(α)\ge S,\qquad β R\le ρ(4S+80ρ(W+S))=O(\sqrt W).
$$
This works also for n=1, when the real term pays the entire threshold.

Set d=ceil √W. The local determinant loss in (1) is K=O(√W). Indeed αH/d=O(√W), (log d)/ρ=O(W^{1/3} log W), and dα log(4/α)/ρ tends to zero by H>exp(2√W) and the bounds on t₀. Also α,β are in (0,1) and log(1/(α+β))=L+O(log W).

## Counting and averaging

Let x,y now denote the other two legs. For each prime write e_p=v_p(abc), b_p=log min(ceil √W,ceil log p) and
$$
 E_i=\sum_{p\mid i} b_p(\log e_p-U)_+.
$$
Use the unequal boxes in round 177 with the new weights. To make the dependency explicit, the counting lemma needs only the two-row bound for rational labels of separation (α+β)/d inside [0,1], with finite minima and discounted real norm as in round 178. Its other requirement is F(α)>K+O(√W), which follows from F(α)≥S. The O(√W) here covers the uniform within-box loss, log d and the fixed counting constants. Thus for every u≥U,
$$
 L\le u+\sum_{p\mid xy,\ \log e_p>u} b_p+O(\sqrt W).
$$
If the infimum of the displayed main term is m, integration of the tail from U to m gives (m−U)²≤2(E_x+E_y). Hence
$$
 L\le\sqrt{2(E_x+E_y)}+O(\sqrt W).
$$
Averaging the three bounds and applying concavity gives L≤√(4(E_a+E_b+E_c)/3)+O(√W). The weight cap is (log W)/2+O(1/√W). The product estimate Σ log e_p≤(8/3+o(1))W now gives the claim. In particular the extra term involving the log radical of the modulus leg in IR44 (9) no longer occurs.

## Scope for the Hodge comparison

For the fixed stable fields of [AHE7](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/03-stable-frey-cosets-and-galois-dispersion.md), the low-dyadic identity 2h_F+s=W+O(1) and log h_F=L+O(1) would then give
$$
 2h_F+s\ge(9/32-o(1))\frac{(\log h_F)^2}{\log\log h_F}.
$$
Indeed if W<L² use log W≤2 log L, and otherwise the estimate is immediate. This is strictly weaker than a fixed positive multiple of h_F. There is no assertion of a polynomial radical bound, high-dyadic minimum estimate, marked operation or P0 exit.
