# A sharp level-one gap removed by an unramified quadratic extension

Local deduction pending independent review. For the [level-one minimum](../094/Extraction.md), the upper allowance δ/2 from IR65 is sharp up to an absolute additive constant even for the actual unmodified three-marked line. This is a gap above the degree estimate. The optimal signed cost in this example is negative.

Take t>2 congruent to 2 modulo 4 with t−1,t,t+1 squarefree. There are infinitely many. In this progression each odd prime square removes at most three residue classes. The finite sieves have positive limiting product since Σ 3/p² converges and all factors are positive. The tail beyond Y up to X removes O(X/Y+√X) by summing 3(X/p²+1) up to √(X+1). Put D=t²−1 and x=√(−D). Thus D is squarefree and 3 modulo 8. The signed discriminant is −D and 2 is inert. Write u=t/2.

## Exact minimum

Use f=X−Y at [x:1]. Its zero ideal P=(x−1) has norm t². At each odd p dividing t, exactly one prime above p divides x−1 and does so to order two since the roots ±1 are distinct. Write H for their product. Then

    NH=u,   P=(2)H²,    H²=((x−1)/2),    Γ=(x)(2)H.

Indeed the primes dividing x are precisely the ramified primes, each once. Since the different is (x), the allowable images of f form PΓ*=H/D. The shortest complex absolute value in H is u. For a nonzero element (a+bx)/2 with integers of equal parity, if b=0 its integer value is divisible by u. If b is odd the squared length is at least (1+D)/4=u². If b is nonzero even the squared length is at least D. Both u and (x−1)/2 attain the minimum.

Here ‖f‖=t/√D, h=δ=½ log D, R=½ log(4Du). Thus

    L(x)=−log(2√D),    L(x)−(h−R−δ)=½ log u=δ/2−O(1).

By round 94 no choice of level or positive weight can lower this cost. In particular the level-one excess itself need not be sublinear in height.

## Removing the gap

Put E=ℚ(√(t−1),√(−t−1)), choosing the roots with product x. This is quadratic over F=ℚ(x). The two quadratic discriminants t−1 and −t−1 are coprime. At each finite rational prime at least one of those quadratic extensions is unramified, and adjoining its generator to F gives E. Unramified base change thus proves E/F unramified, including at two.

The element β=(√(t−1)+√(−t−1))/2 satisfies β²=(x−1)/2. Hence (β)=H O_E by ideal factorization. All conjugates have modulus √u. Sending f to β/D realizes exact degree cost, lowering the maximum by ½ log u. There is no new different or reduced contact loss. This is field-module comparison after extension. It does not descend to the original rational-order map.

The same gap vanishes on even tensor powers of the **Hom line** because H² is principal. On odd powers the unnormalized gap is still ½ log u. Tensoring source and target together differs from raising just the IR65 weight. No bound for the original global degree inequality follows.
