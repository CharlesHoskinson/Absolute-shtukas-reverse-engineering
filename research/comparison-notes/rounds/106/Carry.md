# What the second dyadic step remembers

This is a local calculation awaiting review. Write the fixed plane as the graph of an integral matrix B over C, with entrywise powers denoted by brackets. Set

    H(x) = (Bx)^[2] − B x^[2],     J(x) = (Bx)^[4] − B x^[4].

At depth two write the first r top coordinates as a+(q−1)b in C[q]/(q²+1). The pair belongs to the top lattice exactly when

    H(a) ≡ 0 mod 2,     U = H(a)/2,
    J(a) + 2 U^[2] + 2 H(b)^[2] ∈ 2 im(H mod 2) mod 4.          (1)

Here the image uses all integral inputs. Modulo two it is the additive image of the entrywise square followed by the matrix B^[2]−B. In particular halving J(a) requires a separate divisibility check.

**Derivation.** Write Lx=(x,Bx). Lift the top by τ(La)+(q−1)τ(Lb), using Teichmüller entries. All other lifts differ by Vτ(s,t)+V²w. At q=−1 the discrepancy between the bottom block and B times the first block is

    H(a) − 2 H(b) + 2(t−Bs).

Thus t=Bs−U+H(b) is forced once s is chosen. At q=1 the discrepancy is J(a)+2(t^[2]−B s^[2]) modulo four. Substitute t and expand the square modulo two. The discrepancy can be killed by V²w precisely in (1). Conversely the same choices give a simultaneous lift. By multiplication by q²−1 all top multiples of two already lift. Consequently enumeration modulo two in each coordinate gives the exact length of the top quotient.

**Why the carry matters.** Let π²=2 and B=(3+π,3+π). Take a=(1,1) and b=0. Then H(a)=38+22π, U^[2]≡1 modulo two, and J(a)/2≡1+π modulo two. The image of H modulo two is the span of π over the binary field. The carry therefore permits a lift that dropping it would forbid. The [checker](check.py) detects the change to the full index and compares (1) with the independently computed projected ghost index in pure towers.

**Remaining estimate.** For a relative extension of index b₀ and different exponent d, let Gᵢ denote the length gained by enlarging the extended top lattice at stage i in upstairs units. The desired net inequality is G₁+G₂≤2rd. By [first-step descent](../105/Descent.md), it suffices to prove G₂≤r(2d−⌊d/2⌋). The trace estimate gives only 2rd. Equation (1) describes the missing restriction without assuming any bound on the gain.
