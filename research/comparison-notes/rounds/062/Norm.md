# Exact image of unit cups from a single contact-one factor

Local deduction pending review. Fix M=5^n, L_n and its integers O_n as in [Depth](Depth.md). Put a=5u for a rational unit u of either sign, C=O_n[Z]/(Z^M−a). Consider ordinary unit classes with **constant** twist ζ_n, evaluated at the M roots and added, then reduced modulo five. Use the unweighted monic sum and the Kummer realization in [IR40](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md). The generic image in L_n after fixing the twist is exactly the image of

    U_{e_n q_n},        q_n=5/4−1/(4M),       e_n=4·5^(3n−1).          (2)

In particular every class there can be supplied by a single unit 1+cZ. This concerns the ordinary scalar trace. The allowed input must contain the constant twist cup with such a unit. No generation assertion about arbitrary syntomic cohomology is required.

## Proof

Normalize ord(5)=1. The norm of 1+cZ equals 1+a c^M. Define λ₀=a and λ_{j+1}=−5 λ_j^(1/5) with compatible choices in L_n through j+1≤n. These roots exist by expanding the recursion into products of roots of 5, −1 and u as in IR40. The valuations start at one and satisfy q_{j+1}=1+q_j/5. For any c in O_n, step j<n with x=λ_j^(1/5)c^(M/5^(j+1)) gives

    (1+x⁵)/(1+x)⁵ ≡ 1−5x   modulo terms of ord >5/4.

Indeed ord(x)≥1/5 and the error starts at least at 1+2 ord(x). Units differing by terms of order greater than 5/4 have quotient a fifth power by log and exp. Iteration gives [1+a c^M]=[1+λ_n c]. For any representative z in (2) choose c=(z−1)/λ_n. This gives equality of Kummer classes, including the critical depth.

Conversely an arbitrary unit of C has a polynomial representative with unit constant term since the special fiber is local. Factor out the constant and write the rest as a convergent product of 1+c_k Z^k by eliminating coefficients successively. The constant gives an M-th power under the norm. For g=gcd(k,M) each remaining norm is

    (1+c_k^(M/g) a^(k/g))^g.

This follows from the g-fold repetition of the roots of the smaller odd degree. If 5 divides g it is a fifth power. For g=1 and k≥2 it is a fifth power by the same logarithm estimate. The product converges since Z^M=a, and the fifth powers form a closed subgroup. Only k=1 matters, proving (2).

In integer gaps the cutoff in (2) is e_n/(4M)=5^(2n−1). An optimal gap above this value excludes a match, and one below or equal to it gives the explicit construction. The exact digits of c depend on the field and on n. Compatibility across levels is a separate condition.
