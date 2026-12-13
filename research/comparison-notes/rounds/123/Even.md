# The translated grid for powers of two

Local deduction pending review, using the actual [AHE14 grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md). The [odd-support argument](Odd.md) changes at two. Here we compute what the coefficient-one repair tests on the direct even analogue.

Fix odd k≥3. Let D=2ʲ, j≥5, A=D/2−1, B=D/2+1 and L=Aᵏ, R=Bᵏ, H=L+R=DC. Use the curve with roots 0,L,H. It has the desired sorted gaps. The standard substitution x=4X, y=8Y+4X gives model coefficients −(L+H+1)/4 and LH/16, both even. Since C is odd by the alternating sum, v₂(H)=j and the reduction at two is multiplicative. As in IR30 the odd bad primes are precisely those of ABC, with multiplicative reduction. Write

    M=rad(ABC),    N=2M,    T=log(ABC/M).

The formal shadow u₀=AC has fraction A/D and meets every odd condition since H−u₀=BC. AHE14 imposes 8∣u. Thus the **entire** grid consists of

    u=u₀+qM,     q≡−u₀ M⁻¹ modulo 8.

The least absolute value ρ of such q is either 1 or 3. In particular no point of this grid lies closer than M to u₀. This is a distance to the formal shadow, not yet to the period target.

Write t=L/H and use the functions f,w of IR30. As t=1/2+Oₖ(1/D) and u₀/H=1/2−1/D, the triangle inequality for distance to a set gives

    |w(t) exp(s) − ρ M/H| ≤ |f(t)−u₀/H| = Oₖ(1/D).

**Consequence.** On this family the coefficient-one repair for every ε>0 is equivalent to

    max(0,T−log D)=o(log D).

Indeed 2h=log H+Oₖ(1)=k log D+Oₖ(1), and log(N/H)=log D−T+Oₖ(1). If the condition holds, M/H≥D^(−o(1)), so the error term is negligible and s=log(M/H)+Oₖ(1). This gives the repair. If it fails, some subsequence has M/H≤D^(−η) for fixed η>0. The positive slack vanishes there, and the upper estimate gives s≤−min(η,1)log D+Oₖ(1), contradicting the repair.

In particular for k=3 the product ABC is (4^(j−1)−1)(4^(j−1)+3). The allowed log repeated part has a log D term. Requiring it to be o(log D) would be stronger than what the translated grid needs. Thus the passage to base two by simply reusing the odd-denominator lift fails. A separate family could still force a stronger bound.

The [arithmetic test](check.py) checks both possible distances by enumeration modulo eight and uses both gap congruences. No claim about the asymptotic radical growth follows from that test.
