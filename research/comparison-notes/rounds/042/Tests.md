# Two primal tests for IR18

Use [the character at 17](Result.md) and the same hypotheses. Write w=H′−η. For each of A=Z′ and A=w solve the following linear localization problem with an extra unknown binary coefficient b. Only the indicated prime may carry the correction t₁₇.

* For w find P in H¹(G_S,T/64) and a dyadic local class q modulo two.
* For Z′ find P in H¹(G_S,T/256) and a dyadic local class q modulo eight.

In either case include P by multiplication by two into coefficients of modulus N, respectively 128 or 512. Require the resulting localizations to be

    2      8A + 64q
    17     b t₁₇
    others 0.

Here 64q denotes coefficient inclusion. Only the displayed equalities after inclusion are required. Write b_w and b_Z for the two answers. Use the solution for Z′ to set

    t = inv₂(q mod 2 cup e₃χ_{−2}) in binary notation.

Then **ε = b_Z + t b_w modulo two**. Both problems are solvable and all three output bits are independent of the solutions. They use no unknown coefficients from IR18. If b_w=0 then the shorter modulus-64 problem also suffices for Z′ when only ε is desired.

## Proof

Choose z in F₇ as in [Result](Result.md), adding a c₄ integral lift and global torsion to get exactly the residual pair (−15,−15351) on e₁,e₃. Indeed c₁+c₂+c₄ gives (15,−1190) and [Round 35](../035/Result.md) gives the torsion adjustment (−1,1290). Both resulting entries are squares at two. Thus the local z is zero modulo two. CB80 gives η(z),w(z),Z′(z) all divisible by eight. Pairing at level seven now forces b_A=A(z)/8 modulo two. At N=512 use the coefficient inclusion of z. The dyadic error term vanishes on z by its local residual, including when q is only a finite class.

Let y₁,Y be the integral basis from [Round 34](../034/Result.md), with η(y₁)=4 after unit scaling. Both rows A are divisible by eight on y₁ and by 32 on Y by IR17. The free local duals D₁=loc₂ y₁ and D₂=loc₂ Y/4 extend to a basis by [Round 36](../036/Result.md). In particular an integral local primal q exists with evaluations

    q(D₁)=−A(y₁)/8,    q(D₂)=−A(Y)/32.

With this q the tuple annihilates integral classes. It kills F₆ since A there is divisible by eight and t₁₇ vanishes on F₆. It kills z by the selected b_A. Subtract integral reductions and descend as in Result. Finite Poitou–Tate gives a global class with those localizations at either N. Its residual is locally zero since t₁₇ is divisible by eight in local integral cohomology. Injectivity of localization on the residual S-unit classes gives zero globally. Thus the class comes from P at half the coefficient modulus. This proves existence without requiring q in the actual search to be integral.

Conversely test the Z′ tuple against integral Y at modulus 512. The odd torsion gives zero. At two [IR17](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8f6f5dc5fd1bfc4e36bb7bc3c8bb051b17fef6cd/research/independent/18-dyadic-next-digit.md) gives the actual divided local cocycle D₂ with residual e₃χ_{−2}. Therefore

    8Z′(Y) + 256 t = 0 mod 512.

Consequently t=Z′(Y)/32 modulo two. Passing to the primitive η-kernel generator changes Y by a multiple of 8y₁ up to a unit, invisible since Z′(y₁) is divisible by eight. Thus t is precisely IR18's τ modulo two by the oddness of b/4 in IR17. In R=Z′−τw+(2aτ−2c)η the last summand vanishes modulo sixteen on z. This proves the binary formula.

## A short obstruction on any prescribed solution modulo 64

There is another way to extract b_A. Take **any** global primal class P₆ modulo 64 with localization 8A at two and zero elsewhere. Such a class exists by the F₆ divisibility. Let κ be the discrete image of the corrected residual above under L/2 → L[1/2]/L. Its mask in [AP131](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/73-pairing-and-the-integral-lifting-defect.md) is 13=1 XOR 12. In particular it has a strict representative modulo four. The compact boundary of P₆ is locally zero and its pairing with κ equals b_A/2 in ℚ₂/ℤ₂.

To prove this, the boundary of P₆ vanishes modulo two by finite duality with the strict dual group at two-element coefficients, which is zero. Hence P₆ lifts globally to modulus 128. Subtract the specified integral local targets from the lifted localizations. The differences are inclusions 64q_v of residual classes. Dividing the integral differential of a lifted cochain by 128 represents the half-boundary whose double is the boundary of P₆. Its localizations are the integral boundaries of q_v. By local compatibility of connecting maps and the compact pairing, pairing the boundary of P₆ with the discrete residual κ gives the sum of the binary cups of q_v against that residual, divided by two. Explicitly, if dP=128C, then 2C represents the boundary of P₆. Locally write P=target+64Q_v up to coboundary by adjusting cochains, so dQ_v=2C locally. The compact lift (2C,Q_v) reduces modulo two to (0,q_v), giving exactly those local cups. Global reciprocity of the lift against z gives 8A(z)+64 times this binary sum equal to zero modulo 128. This proves the claim. By AP131 the compact pairing can use the boundary reduced modulo four and the strict representative of κ there. This is a reduction of the obstruction, not a supplied global cochain.

## Checking the proposed reduction

One proposed test uses the discrete half of a global integral class with localizations 16R at two and zero elsewhere. That half is always zero. Indeed the residual class is locally zero, hence globally zero, so the class is globally divisible by two. Its half can retain local torsion, which disappears in discrete coefficients. In particular the proposed nonzero 119 component cannot be inferred. The valid use of halving above keeps equality after coefficient inclusion and retains the local torsion correction. The [arithmetic checks source](check.py) and [Lean steps](../../formal/ToricTest.lean) do not solve either global system or decide ε.
