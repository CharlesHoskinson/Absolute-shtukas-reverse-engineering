# What does prime depth detect?

Can a small physical minimum force a second vanishing digit at some bad prime $p\ge5$? At [Pell index 420](rounds/214/Minimum.md) the conductor has strict deficit and the physical norm is below $0.002$. The lift minimizes on the source and stays minimal on all three rational degree-two quotients. Yet all four residues have valuation one at every such prime.

To see why, write $x+y\sqrt2=(3+2\sqrt2)^n$ for even positive $n$. Put $H=x^2$, $P=\operatorname{rad}(xy)$ and write the lift as $u=H-4Pj$. The [cubic comparison](rounds/213/Quotient.md) selects a quotient according to which two roots collide modulo $p$. On this Pell grid the same test for a second digit works on the source and all three raw transports. For $p\ge5$ dividing $xy$, the second digit vanishes exactly when $p$ divides $j$. At $n=420$ we have $j=59802$ and $\gcd(j,4P)=6$. The parity check matters. At $n=210$ the third quotient requires a shift of one grid step, introducing extra vanishing at $5$ and $83$.

How deep can the lift distances go? On a primitive high-dyadic Frey grid with $L+R=H$ and interior lift $u$, put

$$
W=LRH\operatorname{lcm}(u,|u-L|,H-u).
$$

For a finite prime set $S$, let $[W]_S$ retain the full powers at primes in $S$. Write $\Delta$ for the product of successive distances after sorting $0,L,u,H$. For [fixed primes](rounds/218/Depth.md) the proposed ineffective bound is $[W]_S\ll_{S,\epsilon}H^\epsilon\Delta$ for every $\epsilon>0$.

Fix $X\ge2$. Allow $S$ to vary with the lift, with prime product at most $B\ge1$. The [count](rounds/219/Moving.md) gives at most $BX^{o(1)}$ distinct primitive pairs $(L,H)$ with $H\le X$ admitting such a lift and set with $[W]_S\ge\Delta$.

Can one pay that factor $B$ for each individual lift? Take all primes dividing $LRH$ and $B=\operatorname{rad}(LRH)$. In the [counterexamples](rounds/220/Charge.md) a growing prime can occur to high multiplicity in the lcm. Even $[W]_S\ll_\epsilon BH^\epsilon LRH$ fails for every $0<\epsilon<1/9$. The physical minima tend to zero, but these examples have conductor surplus.

Return to Pell minima with $L=1$ and take $S$ to be the primes dividing $xy$. Set $Z=xy/P$ and $T=\operatorname{lcm}(2n,Z)$. Suppose $Z\ge100n$. For each prime $p\ge5$ dividing $\gcd(j,P)$, let $d$ be the order of $(3+2\sqrt2)^2$ modulo a prime above $p$. The [order argument](rounds/221/Order.md) uses the nearest integer estimate $j=Z/\sqrt8+O(Z/n)$ to obtain $d^3\ll T^2$.

Along sequences with the additional bound $T\le n^{3/2-\delta}$ for fixed $\delta>0$, estimates for uncapped valuations and separate arguments at $2$ and $3$ give $[W]_S/(P\Delta)=H^{o(1)}$. For the eventual strict-deficit family $n=105\cdot2^i$ with $i\ge1$, we do not know whether $T\le n^{3/2-\delta}$ for some fixed $\delta>0$ holds on an infinite subsequence. These paper arguments await independent review.
