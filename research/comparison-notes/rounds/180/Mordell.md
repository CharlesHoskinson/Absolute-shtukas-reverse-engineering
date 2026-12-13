# The low-dyadic problem on Mordell curves

A direct alternative to optimizing [the logarithmic bound](../179/Height.md). The following reduction targets the finite inequality identified in [AHE7](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/03-stable-frey-cosets-and-galois-dispersion.md). It supplies no height bound.

Use signed pairwise coprime a+b=c with b even, k=v₂(b) in {1,2,3}, and abc nonzero. Write H=max(|a|,|b|,|c|), R=rad(abc). The existence of absolute constants with log H ≪ log R on this family is equivalent to the following restricted statement.

* For every nonzero signed seventh-power-free D with 1≤v₂(D)≤3, take rational points y²=x³+D with xy nonzero, v₂(x)=0 and both coordinates units outside the primes dividing D (numerators and denominators). Then h(x) ≪ log |D|, where h is logarithmic projective height.

## Construction and exact losses

For each p|abc take r_p in {0,…,5} representing
$$
 v_p(b)+2v_p(a)+3v_p(c)\pmod 6.
$$
Take D₀ of sign b with these exponents after choosing c positive by a common sign change. Then D₀a/b is a rational cube and D₀c/b a positive rational square, since r_p≡v_p(b)−v_p(a) modulo 3 and r_p≡v_p(b)−v_p(c) modulo 2. But primes of abc with exponent divisible by six could disappear. To retain them, use the coefficient D obtained by replacing zero residues on abc by six. Set X³=Da/b and Y²=Dc/b. Both coordinates are units outside D by their defining equations. Also v₂(X)=0, v₂(D)=k, and |D|≤R⁶.

The allowance for exponent six matters. For (a,b,c)=(1,1458,1459) we have b=2·3⁶. Normalizing to D₀ would give v₃(x)=−2 at a prime outside the support of D₀. Discarding that denominator would silently exclude a required case.

Now X³/D=a/b, so log H≤log 2+3h(X)+log |D|. The proposed point bound therefore gives the desired inequality.

## Reverse direction

Given such a point reduce x³/D=a/b in lowest terms and put c=a+b. Then y²/D=c/b. At 2 the first fraction has valuation −v₂(D), giving precisely the required dyadic condition. Away from D both fractions are units, so abc is supported on D. Consequently log R≤log |D| and 3h(x)≤log |D|+log H. This proves the converse. Merely requiring integral coordinates outside D would leave the primes in the numerators uncontrolled.

## A first falsifiable target

Write x=u/q² and y=v/q³ with integral u,v,q, q positive and uv coprime to q. The denominator shape follows because a negative valuation of x gives 2v_p(y)=3v_p(x), and conversely. We have
$$
 v²-u³=Dq⁶.
$$
For the constructed point, q is exactly the product over p dividing b of p to the power floor((v_p(b)−1)/6), so q⁶≤|b|≤q⁶R⁶. Thus even a bound on q alone controls the even leg. The odd numerator may still be large. The first test for a descent is to bound log q by O(log |D|) without feeding in a height bound for x or b. A proof that uses only the denominator formula is circular. The curve here is an auxiliary Mordell curve, distinct from the Frey curve. The reduction addresses neither the high-dyadic period cancellation nor the marked operation.

## A denominator-only criterion that suffices

We can remove the numerator problem by changing which leg plays the role of b. Allow the following three pairs of local valuations in addition to the original ones, always requiring 1≤v₂(D)≤6 and the same support conditions. Take v₂(D)=3,6,3 and v₂(y)=2,4,3 respectively, with v₂(x)=v₂(D)/3. In these cases v₂(y²/D)=1,2,3 respectively and x³/D is a unit. The reconstructed c is now the even leg. In fact **log q ≪ log |D| on the combined families is equivalent to the original low-dyadic bound**.

For sufficiency choose b of maximum absolute value by permuting the signed zero-sum triple and restoring a+b=c. If b is odd choose c even. The same residue construction applies and gives precisely the additional valuations since r₂ is the positive representative of 3k modulo 6. Hence H=|b|≤q⁶R⁶. Conversely the reconstructed triple always has the required dyadic valuation and 2 log q≤h(x). The reverse height argument above applies unchanged. In particular a descent can focus entirely on common denominators, provided it covers these extra dyadic cases.
