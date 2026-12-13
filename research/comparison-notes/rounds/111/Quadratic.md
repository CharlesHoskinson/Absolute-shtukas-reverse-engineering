# Binary lines at all depths over a dyadic source of ramification index two

Proposed local proof awaiting independent review. Use the fixed plane and metric in [IR70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/72-qwitt-filtered-planes.md) and [IR71](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/73-absolute-planes.md).

**Claim.** Let K be any finite extension of ℚ₂ of absolute ramification index two. Let W be any line in K². At every depth j and for every finite extension L/K the decrease Δ of the normalized index Xⱼ=Eⱼ/(ef 2ʲ) is at most 1/6, and the different pays for it. Hence the full fixed-line degree cannot increase under any number field extension if every dyadic source has ramification index at most two. Use [IR73](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/75-free-envelope.md) for unramified sources and IR71 (18) at odd places.

Write b for the relative ramification index and D for the relative different exponent. The charge is D/(4b). If b≥3 this is at least 1/6 by D≥b−1. If b=2 then D≥2 by wild ramification. For b=1 the index is unchanged by IR71 (18). It remains to bound Δ.

## Two coefficients

Let U be the unramified integer ring with residue degree f and Frobenius φ. Write C=U+πU for the source integer ring with uniformizer π. In a unit chart the slope is y=A+πB. Subtract a best rational integer-ring approximation to A by an integral prime-base shear. This preserves every local index. Write s=v₂(A), t=v₂(B), allowing infinity. If A is nonzero its leading residue lies outside 𝔽₂, hence v₂(φA−A)=s. The best approximation to y has valuation min(s,t+1/2). The zero slope has zero index.

Write hₐ=δₐ/f for the bottom projection lengths of IR70 (8). They are nondecreasing by V. By IR70 (2),

    Xⱼ = Σ_(1≤a<j) hₐ/2^(a+2) + hⱼ/2^(j+1) ≤ Σ_(a≥1) hₐ/2^(a+2).

We have hₐ=0 for a≤min(s,t) by IR70 Theorem 1. The target index is at least the absolute minimum in IR71 (15).

## The unramified coordinate

Use IR70 (9) with p=2. Let Lₐ be the projection of Λₐ to its first coordinate u in Frac(U)², and Vₐ the projection of Λₐ ∩ Z to that coordinate. Then

    L₀=U²,    Lₐ₊₁=U²+φ(Lₐ)+φ(Vₐ)/2.

Every coefficient π^(2^l)/2^l of a remaining position in g₀ is integral, since 2^(l−1)≥l for l≥0. The lattice Yₐ=g₀(Λₐ) thus equals Lₐ+C² as it contains C². For u∈Vₐ the vector u differs by an integral vector from (w,yw). The two coefficients in the basis 1,π give

    B u₁∈U,              u₂−A u₁∈U.                              (1)

Indeed w−u₁ is integral, so y u₁−u₂ is integral. Hence Lₐ⊆2^(−t−1)U² when t is finite. The projection u₂−y u₁ has π coefficient of pole order at most one, and this coefficient contributes nothing if u₁ has pole order at most t. Here pole order means max(0,−v₂).

For the constant coefficient compare Lₐ with the unramified recursion M₀=U², Mₐ₊₁=φ(Mₐ+(Mₐ∩graph A)/2). Then

    Lₐ ⊆ Mₐ₋₁/2    for a≥1.                                     (2)

The first step is immediate. For u∈Vₐ subtract (0,u₂−Au₁)∈U². The remainder lies in Lₐ∩graph A. The recursion now gives (2) by induction. By IR71 (13),(15), the projection of Mₐ₋₁ along graph A has pole order ceil(max(0,a−1−s)/2). Thus the constant coefficient contributes at most 1+floor(max(0,a−s)/2) to hₐ. Each pole order bounds the corresponding length divided by f.

## Early bounds

* At stage one h₁≤1. The discrepancy modulo two is (y²−y)x². Squares in C/2 depend only on the residue since π² vanishes there.
* If s≥1 and t=0 or 1, then h₂≤1. Use the bottom discrepancy formula in [round 106](../106/Carry.md) before imposing its vanishing. When t=0, y has uniformizer valuation one. The middle equation forces the input a to be divisible by π. Then J(a) is divisible by four, H(a)/2 is divisible by π and H(b')² vanishes modulo two for any second input b'. Only twice the first discrepancy image remains. When t=1, y is divisible by two. The first discrepancy image vanishes modulo two and H(b')² does too. The remaining J(a)+2(H(a)/2)² is a fixed multiple of 2a⁴ modulo four, depending only on the residue of a.
* If s=0 then Lₐ has pole order at most ceil(a/2). Write Nₐ for its maximum pole order. Every u∈Vₐ, a≥1, satisfies u₂−φ(A)u₁ of pole order at most Nₐ₋₁ by the recursion and (1), provided Nₐ₋₁≥1. If Nₐ₋₁=0 the same conclusion holds for a=1 because V₀ lies exactly on graph y in g₀ coordinates and its u projection reduces to graph A modulo two. More explicitly, for w=c+πd the constant coefficient of yw is Ac + Bd·constant(π²), hence is Ac modulo two. For a≥2, Nₐ₋₁≥1 since V₀ contains (1,A). As φA−A is a unit, (1) implies Nₐ₊₁≤max(Nₐ,Nₐ₋₁+1). This proves the assertion. Thus hₐ≤ceil(a/2) plus at most one for the π coefficient, which can first contribute at a=2t+1.
* If s=1 and t≥2 then h₃≤1. For u∈V₁ one has u₂−Au₁∈2U. To see this, the only older position in Λ₁ comes from shifting (Λ₀∩Z)+2Λ₀. Its second entry is divisible by two since y is. The constant part of the older contribution to the second coordinate is therefore even. In the first coordinate it is integral, and multiplication by A makes it even. The product πB with the π part of the first coordinate also contributes an even constant since that part is integral. This proves the congruence. Hence every u∈L₂ has u₂−φ(A)u₁ integral, since the second coordinate of L₁ is integral by y∈2C. By (1), u∈V₂ then has first coordinate of pole order at most one, as v₂(φA−A)=1. Its second coordinate is integral. Consequently L₃ has first pole order at most two and second at most one. The π coefficient of the projection is integral and the constant has pole order at most one.

## Summation

The following bounds apply at positive depth. For s≥1,t=0 the displayed target bound requires j≥3. At j=1,2 use Xⱼ≤1/4 and target index at least 1/8. For the rows with both s,t positive the source index vanishes at depth one, so use j≥2 there.

| Case | Source upper bound | Target lower bound |
|---|---:|---:|
| s=0, t=0 | 3/8 | 1/4 |
| s≥1, t=0 | 5/16 | 21/128 |
| s=0, t≥1 | 19/48 | 1/4 |
| s≥1, t=1 | 3/16 | 1/32 |
| s=1, t≥2 | 5/24 | 1/16 |
| s≥2, t≥2 | 1/6 | 0 |

For t=0 both coefficient pole orders are at most one. For t=1 and s≥1 the first coordinate has pole order at most two and the second at most one by (1) and the recursion, so hₐ≤2. These bounds and the early estimates give rows one, two and four. For row three the series for ceil(a/2) contributes 1/3 and the possible extra term starting at three contributes 1/16. For the last two rows start the constant bound (2) after s, using the weaker bound with s=2 if s≥2. The series with terms 1,2,2,3,3,… after s contributes 5/(12·2^s). A π contribution is possible only after t since Nₐ≤a. Thus for the last row add at most 1/16. For the fifth row the improvement at a=3 removes at least as much as the entire π contribution. If t=2 this saves 2/32 against an addition of 1/16. Otherwise it saves 1/32 against at most 1/32.

All target bounds follow from the alternating digits of IR71 (15). Subtraction gives Δ≤1/6. The [Lean file](../../formal/QuadraticSource.lean) checks the numerical implications only. [Tests](check.py) compare the early bounds and projected ghost matrices on finite examples.
