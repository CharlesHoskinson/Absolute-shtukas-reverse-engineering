# Conductor corrections to the Gaussian Hodge obstruction

**Local deduction conditional on Brox's [IR38](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3c9706c257c0b31f23d964a564bc3168442a7615/research/independent/40-gaussian-lifts.md) and [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md), pending review.** We address the first question of [CP-IR38](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3c9706c257c0b31f23d964a564bc3168442a7615/checkpoints/CP-IR38-gaussian-lifts.md). This note concerns the actual rational Hodge minimum s on those curves. It does not identify that extension with SC3.

Write t=L/H, N_E=rad(LRH), h=h_F, w=π/(4KK_c), and

    D = log(H/N_E),     D₊ = max(0,D),     A = −log S_lift.

On compact interior shapes w is bounded above and below by positive constants. The exact admissible progression of u has step 4N_E. Put r₀=H f(t)−u for the specified lift. Then

    exp(s) = dist(r₀,4N_E Z)/(Hw),       |r₀| = Hw exp(−A).

In particular the specified lift minimizes exactly when D≤A+log(2/w), uniquely under strict inequality. At equality it ties. At all points the nearest grid point gives s≤log(2/w)−D. If the distance vanishes interpret s as minus infinity.

## A coefficient below one fails without a conductor hypothesis

Fix 0≤c<1, any prescribed ρ(h)=o(h), and any interior limiting shape. There are curves meeting all IR38 dispersion and avoidance conclusions with

    s + c D₊ + |ρ(h)| → −∞.

Indeed choose a nonnegative constant B bounding log(2/w) from above. Eventually A≥0, so s≤−A and s+D₊≤B. Their convex combination gives

    s + c D₊ ≤ −(1−c) A + c B.

Apply IR38 with Ψ(h)=sqrt(h/(1+|ρ(h)|)) for large h. Then A≥h/Ψ(h), which dominates 1+|ρ(h)| by a factor tending to infinity. This requires no assumption about the actual conductor beyond the exact grid. It also rules out any smaller correction, including cD.

## At and beyond one, a dichotomy with a fixed exponent

Choose a sequence of admissible pairs (J,r) as in IR38 with J increasing and the dispersion bounds tending to zero. For each pair first freeze the construction including k=2r and its real solution x_k. Then take n arbitrarily large with the prescribed approximation in IR38 §4. For fixed sufficiently large k, (12) and the progression give A=log a+O_k(1), while log H=2kr log a+O_k(1). Hence A/h tends to 1/(kr) in that row. Fix 0<η<1. At least one of the following holds.

1. Some fixed row has infinitely many n with D>ηA. They satisfy N_E≤H^(1−η/(4kr)) for all sufficiently large such n. The primitive triples therefore violate the rational abc conjecture for a fixed positive exponent. Indeed for β=η/(4kr), any 0<ε<β/(1−β) gives H/N_E^(1+ε) tending to infinity.
2. Every row eventually satisfies D≤ηA. Given any ρ=o(h), choose n successively so large that |ρ(h)|≤A/j and A≥j on row j, in addition to all the diagonal requirements of IR38. The specified lifts are then unique minimizers, since A−D→∞. For any fixed c≥0 with cη<1 we have s+cD₊+|ρ(h)|→−∞ along this dispersed sequence.

Thus for **any fixed finite c≥0**, a uniform lower bound s≥−cD₊−|ρ(h)|−O(1) valid along every such dispersed sequence would itself force a fixed-exponent abc counterfamily. Choose η with cη<1. This is a logical obstruction to using that bound in an abc proof. We do not assert which alternative occurs. In particular no abc assumption enters the result for c<1.

One can also take η_j=1/(j+1) separately on each fixed row. Either a single row again gives a fixed positive exponent, or a diagonal sequence has D₊=o(A), unique specified minimizers and the same failure simultaneously for all fixed c for the chosen ρ. On this second sequence A=o(h), so a qualitative sublinear statement along a sequence remains possible. This argument supplies neither a lower bound for N_E on the original progression nor an unconditional choice of the minimizing lift there.
