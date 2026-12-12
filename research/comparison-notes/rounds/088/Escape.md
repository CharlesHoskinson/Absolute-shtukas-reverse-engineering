# A quadratic CM extension can remove the projective obstruction

Local theorem pending independent review. Use the cost definitions in [IR61](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f9579a495db340679c2b220e9ff7869ce4b3e4c5/research/independent/63-small-generators.md) and [IR60](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d9cd78fcaefcd2ed0652d168cb38aa45c50b454f/research/independent/62-fourier-towers.md). Write C_n(z+1/z)=z^n+z^(−n). For primes p≡7 mod 120 put q=10p+12 and

    g(X)=q(C_p(X)+C_{p−1}(X))−1,    A=Q(x),    g(x)=0.

Then A is totally real of degree p. Every totally real enlargement and every tower presenting it has a noncyclic step of degree r≥p with rη≥p log(3√3/2)/4. But for θ+θ^(−1)=x the single step Q⊂A(θ) of degree 2p has

    η=log(q)/p,      rη=2 log(q),      δ_{A(θ)}=O(log p).

Thus the obstruction for totally real enlargements cannot be extended indiscriminately to CM enlargements. This is a different family from [round 87](../087/Barrier.md). There are infinitely many indicated primes by Dirichlet.

## Field and group

The reciprocal of g is Eisenstein at two. Its constant coefficient is q with v₂(q)=1, and g(0) is odd. At t_j=2πj/(2p−1), j=0,…,p−1,

    C_p(2 cos t_j)+C_{p−1}(2 cos t_j)=4(−1)^j cos(t_j/2).

The smallest absolute value is 4 sin(π/(4p−2))≥4/(2p−1), by the chord bound for sine. Multiplying by q makes every peak exceed one in magnitude. The signs alternate, ending positive. At π the sum is zero, hence g is negative. This gives p distinct roots in (−2,2). The extension A(θ)/A is therefore totally imaginary quadratic and θ has all complex conjugates on the unit circle.

At x=0,…,4 modulo 5 the values of g are 0,0,2,4,1. Its derivatives there are 1,4,0,1,4. The recurrence on the values and derivatives has period dividing 120 at these inputs. Indeed away from ±2 the two characteristic roots lie in the multiplicative group of the quadratic finite field, and differentiating introduces a factor n. At ±2 use C'_n(2)=n² and parity. Alternatively iterate the recurrence as in [check.py](check.py). Hence precisely two roots are in Q₅ by simple lifting and integrality at 5. The decomposition group fixes both and contains a nonidentity element because p>2. No assertion of unramifiedness at 5 is required.

The prime degree group argument in [Projective](../087/Projective.md) now applies verbatim starting at its second section. In particular the normal closure has a nonabelian simple factor of order divisible by p. These examples escape the solvable and bounded-factor cases. Its last real-place estimate gives the claimed cost in totally real towers.

## Local norms and a direct integral route

At a prime ℓ dividing q, normalize v(ℓ)=1 and write a=v(q). Every root of g has v(x)=−a/p. Indeed a nonnegative valuation would make g(x) a unit, and for negative valuation the monic leading term of C_p+C_{p−1} strictly dominates. The two reciprocal roots above x have valuations ±a/p. At all other finite places the roots θ are units. This proves the projective formula by taking the largest absolute value of all conjugates at each place. The independent integers qθ^j for −p≤j<p have house q. The determinant bound for their embedding matrix gives δ≤log(2p)+2 log q.

For a direct IR60 presentation put z=q^(1/p) and β=zθ. Both are integral by the same calculation. Their log houses equal log(q)/p and the relative degrees in the tower adjoining z then β are at most p and 2p. The final field has degree ≤2p² and normalized log discriminant O(log p). Indeed the spanning monomials z^i β^j for 0≤i<p, 0≤j<2p have house ≤q³. Select a rational basis and use Hadamard again. Thus the displayed IR60 cost is O((log p)³). By [round 87's house argument](../087/Barrier.md) this last enlargement cannot be CM for large p. The CM claim concerns the projective presentation before adjoining z. Diophantine consequences retain every external hypothesis of IR60.
