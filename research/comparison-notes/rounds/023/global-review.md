# Adversarial review of the weight-four obstruction

I find the two asymptotic inequalities valid on the specified reconstruction inputs. The index comes from critical-depth primes, with the reduced conductor already included once. The argument does not imply a contradiction to a height bound on the primal line.

## Arithmetic checks

The progression fixes n and n−2 modulo 11 at 5 and 3. The difference 5⁵−3⁵=2882=23·121+99 gives exactly one factor 11 in B. Also B≡2 mod 4 by odd fifth powers. The two odd bases have gcd one, and subtracting the fifth powers preserves primitivity. For each p other than 2,11 the progression step is invertible modulo p². Two excluded residues cost at most 2N/p²+2. Summing over integers through the square root suffices even for the accumulated rounding errors. The bound 2(1/9+1/3)=8/9 leaves positive lower density. In particular the construction does not need infinitely many pairs of twin primes.

A potentially dangerous denominator would be the depth lcm over the entire triple. [AP19–20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md) allow the coordinate tests individually. For a coefficient prime p outside the fixed set, one witness each of depths 5,1,5 gives integral coordinates even if a different witness has depth divisible by p. Passing to split Tate fields costs at most two. The three CB41 f-values have only denominator three, and applying f to a cyclic difference with nonisolated label gives a unit. Thus a_p=0 with only fixed exceptions. It is legitimate for the coefficient prime itself to be one of the witnesses.

At these primes p>6, [CB28](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/17-finite-moment-filtration.md) gives that the truncation just above the bottom vanishes modulo p for X while its full reduction survives. For Z all positive indices have depth at least ten and disappear. The bottom injects modulo p and has dimension one since twist five is neither trivial nor cyclotomic modulo p. The exact coefficient sequence and saturation of the valuation kernel justify the congruence in the integral pure lattice. Replacing X by H changes this congruence by a multiple of p. Projection gives t_p≥1 even if the bottom constant vanishes. No converse or equality of image lattices is needed. For the full degree statement retain the stated nonvanishing and common realization hypotheses at the other active places.

## Degree and metric

At an active coefficient prime the primal reduced basis has exponent a_p+1. Its dual has exponent −a_p−1 and the reduced boundary exponent is t_p−1. Their difference is a_p+t_p. This independently checks the index and the single-layer convention in [CB98 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md). The benchmark degree is log covol(M)−log I by taking the negative logarithm of the dual sublattice covolume. On the smaller-first ordering B/C=10/n+O(1/n²), so h_infty=log n+O(1). The [CB100](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md) functional norm is multiplied by ‖η‖, yielding the correction −log ‖η‖=−3 log log n+O(1). Interchanging the summands does not affect the two prime sets used in the finite argument.

Writing P=n(n−2), the discarded prime contribution to log P is bounded by Σ_{p in S} log p because P is squarefree. Then log I≥log P−O(1)=2h/5−O(1) and R_*≤2PB. Hence log R_*−h−log I≤log(2B/C)+O(1)≤−h/5+O(1). Applying CB41.4 retains the O(log(2+h)) error. This is an upper bound for the boundary degree, with the sign appropriate to the claimed obstruction.

## Independent capped computation

Trial division counted 650 squarefree pairs for 0≤j<1000. At j=112 the two bases 27109 and 27107 are prime. Direct integer arithmetic gives

    A = 14635490389943241652307
    B = 5399952119906322242 = 2·11·245452369086651011
    C = 14640890342063147974549
    P = 734843663.

Trial division verified the remaining factor is prime. Both bases are coprime to 96(5⁶−1)(13⁶−1)·5·7·11·31, covering the displayed smoothing and weight factors. The ratios log P/h and log(B/C)/h are 0.3999985544 and −0.1548878720. The latter agrees with −1/5+log(10)/h+O(1/(nh)). These numbers check the finite arithmetic and leading-size calculation. They do not compute I exactly or evaluate an unknown real comparison constant.
