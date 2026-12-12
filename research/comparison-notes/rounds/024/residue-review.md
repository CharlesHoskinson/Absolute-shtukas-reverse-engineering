# Audit of the transported basis and doubled collision

I find the lower bound in [Result](Result.md) and the doubled-residue refinement in [Prior](Prior.md) valid under their stated reconstruction inputs. The refinement requires the exact finite basis or equivalent second-digit control. The residual Vandermonde in Result alone would leave a gap at that step.

## Transport and normalization

Powering on Kummer extensions sends the bottom basis vector to the power multiplier times the target bottom, leaving the top quotient unchanged. Hence the map out of depth i into depth d uses d/i. A compatible tower of a Teichmüller unit contributes zero to the cocycle and to the adjusted logarithm. With the extra twist unchanged, the row multiplier is (d/i)^j. All inversions used here are integral for p>k+2 and p∤d. The convergence input for auxiliary moments is AP34, whereas their Hodge specializations need AP63/67. The determinant and the actual bottom normalization require CB25/A97. The interpolation calculation cannot by itself prove any of those comparisons.

The columns in Result divided by their leading parameters and the unscaled last coordinate vector have unit determinant. Restoring the parameters and p^(k+1) on the bottom yields exactly the prescribed covolume. If d avoids 0 through k modulo p then 1 is distinct from all nodes d/i. Both the monic remainder and every Lagrange coefficient at 1 are nonzero. Thus after division by p^(d−k−1) the primitive moving vector reduces to the bottom alone. The correction from rZ has order at least k+1 after this division. Projection along the integral mark of unit valuation d identifies the pure and mixed quotients. Reversing the sign of either oriented moving direction requires the corresponding change of the relation, and does not change the wedge order.

## Checking the first colliding digit

Use M=k+1 and divide the actual AP65 rows by R_j=(−1)^(j+1)(k)_j(2d)^j. The leading X/t and A/t² columns become −U E(1/d) and +3·2^(k−1)U E(1/(2d)), respectively. In particular the analytic coefficient has a plus sign after row division. The bottom input must be divided by R_k as well when testing cancellation. With l=2d−p,

    1/(2d)−1/l = −p/(2dl).

Thus the derivative coefficient after dividing by p is negative, as stated. The exact [A164](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/research/kummer-frobenius/A32/odd-primes.md) normalized finite basis differs from E(1/i) only at i=1, by a column of minimum order p−2−k. If l=1, p=2d−1≥2k+1 makes this at least two. Otherwise the lth column is exact. Consequently the analytic column in S coordinates really has constant part e_l and derivative part −p S⁻¹E′(1/l)/(2dl) modulo p². The unnormalized moment columns need not have this property.

On the last pair the X and analytic determinant gains exactly one digit by the confluent Vandermonde. For X and bottom it gains none. Subtracting s=d−M from the raw orders d+2d+1 and d+M+ν after charging 2M−1 gives T+1 and ν+1 with T=2d−M+1. The common leading term can cancel only at ν=T. A pair other than the last two has denominator exponent at most 2M−2, with equality only at M−2,M. If l=M−2 the latter pair sees the constant e_l and still attains T+1. Otherwise that pair gains at least one digit. After cancellation it gains exactly one because the derivative and bottom together with X have independent projections on the last three rows, and X has nonzero last coordinate. All remaining pairs lose at most 2M−3 and cannot improve T+2. This also explains why the boundary node l=M−2 must be separated.

## Independent finite check

A modular elimination used the **corrected finite matrix modulo p²**, with auxiliary unit 1+p. It solved for all three columns E(1/d), E(1/(2d)), E(∞) simultaneously. For each collision the calculation forced cancellation by adding p times the unique appropriate nonzero scalar multiple of the normalized bottom to the analytic vector. Across 378 cases at primes 7 through 47 and even 4≤k≤20 with k+2<p and k<d<p, the M−2,M minor was a unit in all 84 boundary cases and exactly p-divisible in all 294 interior cases. Six cases had k=p−3, when the first-column correction survives modulo p². These tests concern the algebra of possible cancellation and make no claim that an actual cyclotomic parameter realizes a prescribed residue.
