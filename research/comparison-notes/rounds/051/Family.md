# A fixed admissible line with small conductor and small physical size

**Local deduction on the high-dyadic Frey comparison.** Write H for the largest gap and N for the conductor. Fix 0<σ<1/2. There is an unbounded sequence of semistable rational Frey curves with a specified admissible lift on the line z=3/11 such that

    N/H ≪ (log H)^(−σ),
    S_lift ≍ (log H)^(−1+2σ).

In particular both ratios N/H and the physical size tend to zero, in a compact range of shapes. The size upper bound transfers to the minimum. The matching lower bound concerns the displayed lift only. These are logarithmic savings, compatible with the sharp conductor inequality with any fixed positive exponent loss.

## Arithmetic progression

Take k a positive power of eleven, m,n positive integers and

    a=5k(2m+1),   b=10kn,   L=3^b,   R=2^a,   H=L+R.

Then L≡1 modulo four and R is divisible by 32. Thus the minimal model and semistability check of [IR30 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/628bd329fae52d59274ebb1dc54757d0c7f721d0/research/independent/32-cubic-hodge-obstruction.md) applies directly to the ordered roots −L,0,R. In particular N=6 rad(H). As 2⁵≡−1 and 3¹⁰≡1 modulo eleven, lifting to the k-th powers gives 11k dividing H. Hence N/H≤6/k. More precisely rad(H)≤H/k, with a single factor of eleven retained. This loss of one factor matters in using depth to bound the conductor.

For u=3H/11 the factors d_L=3 and d_R=8 divide u and H−u respectively. Also d_H=rad(H) divides H/11 since 121 divides H. The products required in [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) divide by coprimality. Thus z=u/H=3/11 is on the actual grid. The line has two exceptional parameters t=0,1. A denominator of eleven is possible precisely because a full layer of that prime remains after division.

## Real approximation

Put λ=log 2/log 3. This is irrational by unique factorization. The smooth function F(s)=f(1/(1+exp s)) decreases strictly with nonzero derivative and ranges from one to zero by AHE14. Let ξ>0 be the unique solution of F(ξ)=3/11. We do not need its arithmetic nature.

Take successive large convergents p/q to λ and let k be the largest power of eleven ≤q^θ where θ=σ/(1−σ). Then k≍q^θ and 0<θ<1. Set β=ξ/(10k log 3)−λ/2. Among m=q,...,2q−1 choose m=q+i so that qλ+i p/q modulo one is within 1/(2q) of β+4/q modulo one. The residues form a full grid. Replacing i p/q by iλ costs less than 1/q. Consequently some positive integer n satisfies

    2/q < mλ−n−β < 6/q.

Thus log(R/L)−ξ lies between 20k log(3)/q and 60k log(3)/q. The derivative of F is nonzero at ξ and w stays bounded above and below. This gives S_lift≍k/q. Since log H≍kq, substitution gives both claimed estimates.

[family.py](family.py) uses ball arithmetic to enclose ξ and check five choices at σ=1/3, together with the modular divisibility without materializing the enormous gaps. The [transcript source](family.py) records the exponents, bounds and normalized size intervals. The example with depth one is a negative control. Neither exact minimization nor an asymptotic lower bound for N is tested.
