# Removing the signed-square exceptions in AHE25

This observation concerns the conductor-sensitive estimate (25.2) in [AHE25](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/13-growing-shadow-and-compact-cm-separation.md). It uses the actual AHE14 integral progression. It requires no new period estimate.

Let L+R=H be primitive, let R,H>1, and take an admissible u. Write

    J = 4u−H−L,     K = L²−6LH+H².

**Claim.** Neither J²=K nor J²=−K can occur. In particular the nonsquare qualification in (25.2) can be dropped throughout its interval.

Indeed,

    J²−K = 8[H²−(H−u)(2u+H−L)],
    J²+K = 2[R²+4u(2u−H−L)].

In the first equality case the bracket vanishes, so d_R divides H² since d_R divides H−u. This contradicts d_R>1 and gcd(H,R)=1. In the second case d_H divides R² since d_H divides u, giving the same contradiction. Taking the bracket before reducing is important at 2. The argument permits K or −K to be a square in its own right.

**Stronger moduli.** The first bracket is also 2u²−u(H+L)+HL. Therefore

    8d_L d_H | J²−K,     2d_R | J²+K.

Both multiples are nonzero. For A=max(8d_L d_H,2d_R) it follows that J²≥A−|K|. For a specified lift one may replace d_L,d_H,d_R by the three factors gcd(L,u), gcd(H,u), gcd(R,H−u) of AHE20. For the minimum use the original moduli unless the stronger data are available for the minimizing lift.

For example, on 1/8≤L/H≤1/4 take |K|≤A/8. Since A≤2H², the unmodified analytic bound of AHE25 gives

    4H |f(t)−u/H| ≥ |J|−2|K|/H
                  ≥ (√(7/8)−√2/4)√A ≥ √A/2.

Consequently the physical size is at least π√A/(8H), hence at least π(d_L d_R d_H)^(1/4)/(4H). This is still a restricted inequality. A polynomial lower bound for the conductor does not follow from these identities.
