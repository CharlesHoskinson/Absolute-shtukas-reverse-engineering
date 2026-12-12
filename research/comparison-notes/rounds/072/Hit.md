# A class hitting the fivefold constant on a joint order

Local deduction pending independent review. Assume the relative descent, twist and comparison inputs of [Round 68](../068/Descent.md) and its [trace calculation](../068/Trace.md). At weight two and precision 25 take

    R=Z₅[T,W]/(T²⁵−5,J),   J=∏(W²⁵−a_i),   0≠a_i∈5Z₅

with distinct parameters. The same class may be pulled to the IR35 base using its given root of five. Write d=5−T²⁵ in the prism. The representative

    h=d T⁷ W⁵ + (9 T¹⁰+2d T⁵) W²⁵

has block trace 5u_i for a_i=5u_i of contact one and zero on higher contacts. This holds for any positive finite number of factors.

## Descent before imposing J

Use the presentation in [Descent](../068/Descent.md), adjoining chart differences f,g for T,W. The regular reductions are T²⁵,W^(25m) and the differences. The same level-four truncation and orientation apply because the orientation comes from T. All computations below hold as polynomial identities in W. No rewriting by J is used. In particular they map to the relative envelope for every J by functoriality. For clarity, after reducing T²⁵=5−d, the level of d^i f^j g^k is l=i+j+k. On terms of level at least two apply the divided map by

    T ↦ T⁵, W ↦ W⁵, d ↦ 1, f ↦ L(T,f), g ↦ L(W,g),
    L(x,y)=x⁴y+2x³y²+2x²y³,

with multiplier 5^(l−2). This uses multiplicativity of divided Frobenius on the displayed products even when W powers are above the basis range. Terms of level four or higher vanish on both sides in this truncation.

Write Δ for right minus left. Put

    z₁=Δ(d T⁷ W⁵),
    z₂=d[(10T⁴−7T⁹)W²⁵f+(20T³+6T⁸)W²⁵f²
          −5T¹⁰W²⁴g−10T¹⁰W²³g²],
    z₃=−5d²W¹²⁴g+d W¹²⁵(7T²⁴f+9T²³f²).

Then Δh−z₁+φ₂(z₁)=z₂, φ₂(z₂)=z₃ and φ₂(z₃)=0. For instance before correcting h by c d T⁵ W²⁵ the coefficient of T²⁴W¹²⁵f in the second divided step is −35. The correction adds 5c so c=2 removes the level-one term. The W¹²⁴ contribution in z₃ dies under φ₂ by the extra five. The large T powers in the other two contributions force level at least four or coefficient zero. The [exact expansion](hit.py) checks the identities, including all cross terms.

Each z is normalized and has level at least two. On triples z₁ telescopes. For the parts with one d, after removing d one needs only the linear and quadratic terms in the differences. The derivative of each linear coefficient in its own variable is twice the quadratic coefficient modulo 25, and cross derivatives vanish modulo 25. The d² part only needs linear additivity. Thus the sum gives a descent cochain. This modifies both the T exponent and the W²⁵ coefficient of [Round 71](../071/Sign.md). Its independent direction remains valid.

## Evaluation

In the notation of [Signs](../070/Signs.md), S₂₅ has weight at least four, so the W²⁵ term does not contribute directly. Write C=φ²(E₁) with θ(C)≡1 modulo five. Use S₅=φ(d)dφ(E₁) and the cokernel rule d²b ~ φ(b). The trace is

    d T⁷ y⁵ S₅ ~ φ²(d) T³⁵ y²⁵ C ~ 5 T³⁵ y²⁵ C.

The error has weight above 7/2. If contact is at least two, the last weight is at least 1+35/25+2. Otherwise y²⁵=T²⁵U with θ(U)=u_i, so

    5 T³⁵ y²⁵ C = 5d² T¹⁰ UC ~ 5 T⁵⁰ φ(UC) ~ 5u_i d² ~ 5u_i.

Indeed T⁵⁰=(5−d)² and φ(UC) differs modulo five from the residue of u_i by valuation at least five. The last division is essential. Dropping the term of weight three would lose the constant. Its generic nonvanishing and identification up to a unit with the fivefold first marked residue use [Round 68](../068/Trace.md). This computes a scalar projection only.
