# Prior interpolation theorem and the remaining residues

## Attribution and scope

The pinned A branch already contains the proposed interpolation mechanism. [A164, odd primes](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/research/kummer-frobenius/A32/odd-primes.md), lines 26–61 and 73–81, constructs the entire primitive-valuation lattice, proves the normalized Vandermonde formula, and computes the marked order under explicit residue exclusions. [Main's A32 integration](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/54-arithmetic-node-obstructions.md), lines 30–32, credits this result. The local mirrors therefore give direct priority to A164 for this basis and its stated exact chamber. I found no separate exact extension to the exceptional doubled residues below in the pinned mirrors. No external priority claim is intended.

Take even k≥4, p>k+2 with the good normalization assumptions of CB39 and A164, and k<d<p. Put M=k+1, D=2d and q=t². A164 chooses a depth-one v with q equal to v^D times a tame root of unity. It uses the integral AP34a moments at v^n, n=1,…,M, carried by top 1 and bottom D/n. The Hodge columns after division by p^n reduce to a Vandermonde on 1/n up to units. The determinant input A97 proves equality with the full zero-valuation lattice L. For half-nomes v^n with squared parameters, the top-one transport factor becomes d/n. A164's individual moment basis avoids needing global triples at these auxiliary parameters. Its finite matrix has a correction to the first column. Ignoring that correction beyond the residue calculation needs justification.

## Immediate order consequence

Let X,Z=C+A,H=X−r_p Z have the AP65 meanings, with ν the order of the actual normalized bottom in its Tate lattice, possibly infinite. Write s=ord_L H and b for the order of Z in the free quotient by H. Use the genuine Hodge specialization and lattice inputs of A164. Then throughout k<d<p,

    s=d−M,      t_p=b≥1+min(ν,2d−M)≥1.

Indeed after removing the row units of A164, write E(x)=(1,x,…,x^k) and E(∞) for the last coordinate vector. The normalized lattice basis S reduces to E(1/n) up to column units. The leading columns of X/t, A/t² and C after scalar removal are E(1/d), E(1/(2d)), E(∞) up to units by AP65.1. In S coordinates, actual lattice orders divide component n by p^n. The final coordinate of X/t is a unit by interpolation since d avoids 1,…,k modulo p. Thus X has order d−M, unchanged on subtracting r_p Z since Z is integral and ord_p(r_p)≥d. The raw orders of C,A are M+ν and 2d. Every exterior minor loses at most 2M−1 digits, so subtracting s gives the bound. The valuation of η is a unit and η is integral at these primes. Projection along η identifies the pure and mixed orders by AP70. This lower bound requires no doubled-residue exclusion and no nonvanishing of the bottom.

For 2d modulo p outside 1,…,k−1, A164 already gives equality except at equal raw orders with leading last-pair cancellation, when b=2d−M+2. In particular the entire range p>2d follows from the published local computation.

## Refinement when 2d wraps into the excluded nodes

Let l=2d−p lie in 1,…,M−2 and put T=2d−M+1. Then

    b = 1+min(ν,T),

except when ν=T, l≤M−3 and the initial last-pair minor cancels, in which case b=T+2. The cancellation refers to the minor on M−1,M of X and Z in S coordinates at raw order d+2d+1. This refinement is independent of the lower bound above.

To verify it, use the exact finite basis of A164, normalized by p^n, with the row factors removed. Columns n≥2 are exactly E(1/n). Column one differs from E(1) by terms of order at least p−k−2≥1. If l=1 then p=2d−1≥2k+1, so this error has order ≥2. Consequently column l always agrees with E(1/l) modulo p². By AP65 the normalized analytic column A/t² after a unit scalar is E(1/(2d)) modulo p², since higher terms lose at most (k+1)ord_p(m) at series index m and 2d≥2M. Its S coordinates are therefore

    e_l + p·u S⁻¹ E′(1/l)  modulo p²,    u=−1/(2dl),

where e_l is the lth basis vector. Both last coordinates are divisible by p. The leading last-pair determinant with X/t after division by p is nonzero. Indeed appending E(1/d) and E′(1/l) to the first M−2 columns gives a confluent Vandermonde at distinct nodes with a single double point. Equivalently, a polynomial of degree ≤M−1 vanishing there with the extra derivative condition would have M roots counted with multiplicity. The same pair determinant for the normalized bottom is a unit by the ordinary Vandermonde at infinity.

The two effective orders on the last pair are thus 1+T and 1+ν after subtracting s. Every other pair loses at most 2M−2 digits, so cannot improve this minimum. If equality of the two orders causes cancellation and l=M−2, the pair l,M sees the unit e_l contribution and attains 1+T anyway. For l≤M−3, the pair M−2,M loses one further digit of potential denominator and the analytic column there still has the extra p. Its next leading determinant survives by appending E(1/d), E′(1/l), E(∞) to the first M−3 columns. The same root count proves independence because vanishing at infinity removes the highest coefficient. The unit last coordinate of X/t then gives b=T+2. All other pairs are bounded below by this value after the indicated cancellation.

## Counterchecks

* [CB69](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/44-sharp-absolute-local-lattice.md) asserts diagonal equality for p dividing D. Here p does not divide D. Its cube inclusion remains applicable. The A164 elementary divisors alone do not put the Hodge coordinates in diagonal position.
* [AP65–66](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/39-faithful-marked-quotient.md) supplies the nonbottom minor and both leading nodes. Its diagonal-lattice order formula cannot be invoked unconditionally in this chamber. The extra digit in the excluded residues is precisely the loss of leading last-pair independence.
* [CB28](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/17-finite-moment-filtration.md) gives primitive X at d=M and X zero modulo p for d>M. This agrees with s=d−M. At d>M one must first saturate H. The vanishing of X alone gives no marked order.

A finite-field calculation checked the last-coordinate, pair and confluent triple minors in 418 exceptional cases at primes 7 through 59 and even k from 4 through 18 where admissible. This tests the interpolation algebra, independently of the upstream period assumptions.
