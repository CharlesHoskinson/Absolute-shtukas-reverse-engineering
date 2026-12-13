# The full Hodge minimum at the cusp

How small can the shortest lift be? In one [Pell example](rounds/200/Square.md), a lift has physical size between 0.02352 and 0.02353. This gives an upper bound for the full minimum. A lower bound must cover every competing lift.

## A smaller denominator

Take a primitive triple $L+R=H$ with even gap divisible by 16. For an admissible lift $L<u<H$ on the AHE14 grid, multiply the complements of $u/H$ and $(u-L)/R$ to get

$$
\frac{(H-u)^2}{RH}.
$$

In the example the two original denominators have 35,944 and 35,960 bits. The product reduces to a fraction with denominator 6,103,515,625. Along the corresponding infinite sequence, this square denominator grows like $(\log H)^2$ up to constant factors.

## From one lift to all lifts

Write $X=\log H$ and suppose $L/H\le H^{-\kappa}$ for fixed $0<\kappa\le1$. Assume that $\log(16H/L)$ differs by $O(H^{-\kappa})$ from an integer linear combination of logarithms of fixed positive algebraic numbers with coefficients $O(X)$.

Suppose one interior lift has square denominator $H^{o(1)}$ along the sequence. Then the [transfer argument](rounds/201/Transfer.md) gives a criterion for the full physical minimum $S_{\min}$. With conductor $N$, we have

$$
S_{\min}\ge H^{-o(1)}
\quad\Longleftrightarrow\quad
\max(0,\log(H/(4N)))=o(X).
$$

When the right side holds, one of the three denominator bounds works across the grid. Its degree is at most two, so the logarithm estimate applies uniformly. Conversely, the nearest grid point gives $S_{\min}\ll X(4N)/H$.

## Two curves from one Pell construction

The [paired examples](rounds/202/Pair.md) start with $H=h^2$ and $R=2r^2$. Squaring $h+r\sqrt2$ gives a new triple with $h_2=H+R$ and $H_2=h_2^2$. The even gaps have respective 2-adic valuations three and five. Only the second curve meets the divisibility hypothesis above.

Both full minima tend to zero. On the first curve the [conductor ratio](rounds/202/Pair.md) also tends to zero, even after we include the root discriminant of the fixed stable field. For the second minimum to be at least $H_2^{-o(1)}$, it is necessary and sufficient that both

$$
\log\frac{hr}{\operatorname{rad}(hr)}
\quad\text{and}\quad
\log\frac{h_2}{\operatorname{rad}(h_2)}
$$

be $o(X)$, where the radical counts each prime factor once. Both estimates remain open. These arguments await independent review.
