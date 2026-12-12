# A balanced squarefree section with prescribed finite residues

Local proof pending review. Let F have degree d, δ=log |disc F|/d. Give a fractional ideal L positive archimedean scale factors w_v such that ∏ w_v^[F_v:ℝ]=NL. Embed it by division by w_v at each place, splitting real and imaginary parts at complex places. Let q be a nonzero integral modulus, Q=(Nq)^(1/d), and prescribe one class in L/qL which generates locally at q. For 0<η≤1/8 put

    Y=(100 Q exp(δ/2)/η)^(2d),
    T=64 d Q exp(δ) Y^(2/d)/η.

There exists b in the class with J=(b)L⁻¹ squarefree and

    |v(b)/w_v − T| ≤ 2η T

at all infinite places with either complex embedding. In particular (1−2η)T ≤ (NJ)^(1/d) ≤ (1+2η)T. The conclusion holds with larger T too.

## Lattice estimates

For an integral ideal a put A=(Na)^(2/d). The scaled lattice of Lqa² has covolume

    D_a = 2^(−r₂) exp(dδ/2) (QA)^d,

where r₂ is the number of complex places. Its Euclidean dual has first minimum at least √d exp(−δ)/(QA). Indeed the trace dual ideal is different⁻¹(Lqa²)⁻¹, and its vectors, after multiplication by w_v, have complex coordinates conjugated and doubled for the real dot product. Each nonzero dual ideal element has absolute norm at least the norm of that ideal. Applying quadratic mean versus geometric mean to the d moduli with complex ones repeated gives the bound. The factors of two in the dot product dominate this repetition.

Take a probability density f centered at the vector representing the real number T in each factor. Convolve a uniform cube of half-width ηT/2 with 2d uniform cubes each of half-width ηT/(4d). All cubes use real coordinates. The support is within the stated bounds, and sup f ≤(ηT)^(−d). With the Fourier kernel exp(−2πi x·y), choosing the largest real coordinate of y in each small cube gives

    |f̂(y)| ≤ min(1, d√d/(ηT‖y‖))^(2d).

Indeed the one-coordinate sinc bound is 2d/(πηT|y_i|). For Na≤Y, the dual minimum μ therefore gives ratio ≤1/64 at length μ. There are at most (2j+3)^d dual points of length in [jμ,(j+1)μ), by packing disjoint half-minimum balls. Thus the nonzero dual sum in absolute value is at most

    Σ_{j≥1} (2j+3)^d/(64j)^(2d).

For d=1 the displayed shell estimate alone is insufficient. Use instead 2 points per shell for a rank-one lattice, giving ≤4/64². For d≥2 use 2j+3≤5j and Σ j^(−d)≤2. In both cases the error is ≤64^(−d). Periodizing the continuous compactly supported convolution and summing its absolutely convergent Fourier series therefore gives total f-weight (1±64^(−d))/D_a in any translate of Lqa².

## Squarefree sieve

For (a,q)=1 the class and the condition a² divides J define one translate by the Chinese remainder theorem. For other a the conditions are incompatible. Sum the f-weights with ideal Möbius coefficients. After multiplication by D_1 the main Euler product is at least ζ_F(2)⁻¹≥2^(−d), using at most d local factors per rational prime. For Na≤Y the total relative-to-D_1 error is at most 64^(−d) ζ_F(2)≤32^(−d). Extending the main sum to all ideals costs at most

    Σ_{Na>Y} (Na)^(−2) ≤ ζ_F(3/2)/√Y ≤ 3^d/√Y.

For the actual tail, forget q. Distinct points of the scaled La² lattice differ in maximum place modulus by at least A, by the norm bound. All support points are nonzero and have maximum modulus at most 2T. Thus A≤2T if there is a point, and packing balls of radius A/2 in this maximum norm bounds their number by (1+4T/A)^d≤(6T/A)^d. Multiplying by sup f and D_1 gives total tail at most

    (6 Q exp(δ/2)/η)^d 3^d/√Y = (18/100)^d.

The three errors together are smaller than 2^(−d) even at d=1. The positive remaining weight proves existence. This is an existence estimate. The constants have not been optimized.
