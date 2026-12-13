# How much precision distinguishes Hodge lifts?

Local deduction from [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) and [AHE16](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/08-actual-fw-residue-and-tate-curvature-tests.md). Review pending.

Fix one high dyadic Frey curve. Write M=4N, F=H f(t), A=4KK_c/π. The lifts are u=u₀+Mk of physical norm A|u−F|/H. At multiplicative p≥5 write D=c³−d² and Z=d−Tc in the minimal frame. The raw splitting coefficient −u−e₃ is four times the minimal coefficient. Thus ΔT=−3Δu and ΔZ=3cΔu. Since c is a unit and v_p(M)=1, the reduced residue condition makes Z/p integral with unit slope 3c(M/p) in k. D stays fixed.

Prescribe Z/p modulo p^j_p at each such prime. Put Q=∏p^j_p. By CRT every prescription gives one class of k modulo Q. Rounding gives a representative of norm at most AMQ/(2H). Two distinct representatives of the same class cannot both have norm strictly below AMQ/(2H) by the triangle inequality. Midpoints attain equality for arbitrary real centers. No sharpness for actual elliptic centers is claimed.

If AMQ < 2Hε every prescription occurs below ε. If M=H^o(1) and extra depths are bounded, Q≤M^max(j_p). Since A=O(log H), every prescription then occurs below H^(−1+η) for each fixed η>0 and large H. Existence of such a sequence is open.

At full smoothing depth j_p=v_p(D)−1, Q can be far larger. Uniqueness below the threshold still allows one arbitrarily small lift in the abstract grid. The next test is whether actual residues across curves constrain its real distance to F beyond CRT.
