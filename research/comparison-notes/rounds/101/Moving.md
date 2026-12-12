# A uniform moving-plane version of IR70a over a fixed field

Local deduction on [IR70a](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2ab6dc6eb5b0e9c689363c0e5d5f3459f2826db5/research/independent/72a-qwitt-prime-slopes.md), pending independent review. Fix F and the ambient dimension n. Let W vary among r-planes in Fⁿ in the same coordinate frame. Write H=h₂(W) for its logarithmic Euclidean Plücker height and β for the mean distance of two conjugates, as in IR70a (4). Use precisely the same W on every primitive component of a given level. For N supported on exactly the primes through Y with arbitrary positive exponents,

    β log⁺(Y/(1+H)) − O_{F,n}(1) ≤ ℰ_N(W) ≤ β log Y + O_{F,n}(1).

The lower bound still holds with extra prime factors by monotonicity. Here log⁺x=max(0,log x). The coefficient β on the height loss is sharp for every fixed nonrational orbit type in the sense below. This estimate retains all the intersection dimensions. It allows W to change with Y, including when the power of each prime also changes.

## Controlling a drop in intersection codimension

Use the Galois closure K of F and index the conjugate planes by the d embeddings F→K with repetitions. For an ordered pair A,B let t=r−dim(A∩B). Suppose t>0. Let x,y be their Plücker vectors. Contract y with a coordinate (r−t)-form and wedge the result with x. Some choice of the form and some coordinate P of the wedge are nonzero. Indeed contractions span the t-th exterior power of B, by extending a basis of B to the ambient space and restricting dual forms. The projection of B to the quotient by A has rank t.

At a finite place w scale x and y separately to primitive local coordinates. If the residual projection has rank t'≤t, then the scaled P is divisible by the uniformizer to order at least t−t'. To see this, choose an integral basis adapted to the saturated lattice of A. The wedge tests t-rowed minors of the projected saturated frame of B, with integral coefficients by expansion of the contraction. At most t' pivots are units, so each such minor has the indicated divisibility. This also shows t' cannot exceed t. At infinity the absolute value of P is bounded by the product of the Euclidean norms of x and y, by Cauchy–Schwarz on the complementary minors in that coordinate. Each coordinate of either factor occurs at most once in the sum.

The product formula now bounds the sum over w of (t−t') log Nw divided by [K:ℚ] by 2H. This argument counts rank drops with multiplicity. It does not need a common global integral frame.

## Prime weights

For an unramified prime p of K write c_p for the mean distance between a label and its Frobenius translate, and c'_p for its residual analogue. Average over w above p, which preserves both means by conjugacy. Keeping only the required ordered pairs in the preceding nonnegative bound yields

    0 ≤ c_p−c'_p,        Σ_p (c_p−c'_p) log p ≤ 2(d−1)H.

Indeed one sums the pair bound over d(d−1) ordered pairs and divides by d. By IR70a (5)–(7) the cost differs from Σ_{p≤Y} c'_p log p/p by O_{F,n}(1), uniformly in all exponents. Ramified primes of the fixed closure contribute bounded cost by (1). By the fixed-field prime estimate used in IR70a §5,

    Σ_{p≤X} c_p log p/p = β log X + O_{F,n}(1)   (X≥2).

Only finitely many class functions occur since the labels, dimensions and all distances range over finite sets. This makes the constant uniform in W. The upper bound follows. For the lower bound discard all primes up to X=max(2,1+H). The remaining loss is at most 2(d−1)H/X. Use nonnegativity if Y≤X.

## Sharpness

Start with a nonrational W in a chart [I; A] after permuting rows. Fix a positive integer D clearing the denominators of A. For Z≥2 replace A by D times the product of the primes through Z times A. This is a rational invertible change of frame, preserving every conjugate distance and β. The new plane has height H_Z=O_{F,W}(Z) by expansion of its minors and the ordinary prime number theorem. At squarefree level through Z it has zero cost by the integral chart criterion of [IR70 Theorem 1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2ab6dc6eb5b0e9c689363c0e5d5f3459f2826db5/research/independent/72-qwitt-filtered-planes.md). The lower bound therefore gives 1+H_Z ≫_{F,W} Z. For squarefree levels through Y≥Z only primes larger than Z contribute, and the upper estimate on this interval gives at most β log(Y/Z)+O_{F,n}(1). Thus the lower envelope is attained to bounded error. Higher powers add only bounded cost by (7) and (1).

This concerns the extra index of a framed intersection. It does not establish an upper estimate for the modified determinant in P0.
