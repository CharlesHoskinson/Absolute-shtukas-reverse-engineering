# Fixed prime depth on the full Frey grid

Fix a finite set of primes S. Write [n]ₛ for the S-part of |n|, retaining full multiplicities. For a primitive high-dyadic [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) triple L+R=H, take any admissible lift 0<u<H. Set

    D = lcm(u, |u−L|, H−u),
    Δ = product of the three successive distances in the sorted list 0,L,u,H.

The four points are distinct since d_H>1 divides u and is coprime to L. For every ε>0,

    [LRH]ₛ [D]ₛ ≪_{S,ε} H^ε Δ.                                      (1)

This proposed deduction is ineffective and awaits independent review. It requires no algebraic containment of the minimizing points. AHE14 puts every minimum of physical size at most one in this interior range.

## Proof

Apply the [p-adic Subspace Theorem, Theorem 9.2](https://pub.math.leidenuniv.nl/~evertsejh/dio17-9.pdf#page=2) to the primitive vector (L,H,u). At infinity take the three successive differences in sorted order. These are a unimodular system since summing from zero recovers each coordinate. At p in S take two of L,H,H−L including the divisible one if present, and whichever of u,u−L,u−H has greatest valuation. These also have determinant ±1. Coprimality gives the exact product over all places in this system,

    Δ / ([LRH]ₛ [D]ₛ).

There are finitely many choices. Points where this is below H^(−ε) lie on finitely many rational projective lines. We prove (1) on each such line separately.

Consider the three points in coordinates [L:H:u]

    [0:1:0], [1:0:0], [1:1:1].

At every prime dividing a gap, AHE14 reduces the vector to the corresponding point, including at two. A line through two of these points forces u=0,L or H, all excluded. For a point off the line the associated gap has prime factors only among divisors of the nonzero value of a primitive integral line equation there. Thus at least two of the gaps are supported on a fixed enlargement S' of S.

If all three points miss the line, [the two-variable bound](../001/Result.md) gives bounded H. Otherwise translate and, if necessary, reflect the roots so the pair corresponding to the point on the line is 0,G with G positive. Write J for the remaining root and v for the translated lift. Then |J| and |J−G| are supported on S'. The line contains the collision G=v=0, so v=aG for fixed rational a distinct from 0 and 1. The alternative G=0 is empty. Write K=|J−v|>0.

The lcm of |v|, |v−G| and K divides a fixed integer times GK. Indeed for a=m/n in lowest terms, n divides G and both first distances divide |m(m−n)|G. Thus

    [LRH]ₛ [D]ₛ ≤ C [G]ₛ'² |J| |J−G| K.

On the real side the product of all six distances equals |a(a−1)| G³ |J| |J−G| K. Of the three omitted from Δ, one is a distance inside the triple 0,G,v since three points cannot all be consecutive pairs. That distance is at most C G and the other two are at most H. Consequently

    Δ / ([LRH]ₛ [D]ₛ) ≫ (G / [G]ₛ')² / H².

Now G/[G]ₛ' is exactly the part of LRH outside S'. The two-variable bound with loss ε/2 proves (1). All line-dependent constants may be combined since the exceptional list is finite.

## A test at the actual minimum

Let A and F be the area factor and real center in [round 215](../215/Sieve.md), so physical size σ=A|u−F|/H. Since Δ≤LR|u−L| in either ordering, (1) implies

    |F−L| + Hσ/A ≫_{S,ε} [LRH]ₛ [D]ₛ / (LR H^ε).

In particular a sequence with |F−L|+Hσ/A ≤ H^(1−η) must have [LRH]ₛ [D]ₛ ≪ H^(3−η+ε). This is a joint restriction on the roots and the selected lift. The lcm counts only the largest lift depth at a given prime. Replacing it by a product would count dependent forms. The argument gives no estimate uniform in a moving S and no positive lower bound for σ when the center offset already pays the right side. The global degree inequality remains open.
