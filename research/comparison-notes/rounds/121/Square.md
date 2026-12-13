# Fixed rank at a ramified prime square when 2 ≤ e ≤ p

Proposed local proof for [IR75 question one](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/be75018ebfb53ae8b03e52d555aa85ead7cf7326/checkpoints/CP-IR75-diagonal-closure.md), pending independent review. Use the same plane on every ghost as in [IR70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2ab6dc6eb5b0e9c689363c0e5d5f3459f2826db5/research/independent/72-qwitt-filtered-planes.md). Rank r and corank c are ordered here. Interchanging them can change the answer.

Let e be the absolute ramification index and f the residue degree. Suppose 2≤e≤p. The proposed maximum extra index is

    max E₂ = f ((p−1)u + v).

* For f=1 set u=v=min(r,(e−1)c).
* For f≥2 put N=ec and t=(e−1)c if f=2, t=N otherwise. Then

      u = min(r,N),
      v = min(2r,r+c,N) + min(r−u,t).

One plane attains δ₁=fu and δ₂=fv simultaneously in IR70 (2). The claim concerns the weighted sum. The bound on δ₂ alone in the proof depends on δ₁. The [depth-one result](../113/FixedRanks.md) needs no restriction on e. For e=1 use [the unramified formula](../120/Maximum.md).

## Two layers in the bottom projection

Write C for the integer ring, U for its maximal unramified subring, k for the residue field and σ for Frobenius on U or k. Use a unit chart with dependent coordinates Y times the free ones. In the basis 1,π,…,π^(e−1) write Y=A+Σ πⁱ Bᵢ. In residue calculations reduce all matrices to k. Stack the Bᵢ into B and set

    D=σA−A,   H=ker D ∩ ker B,    x=r−dim H,   d=rank D.

Let Gᵢ be the graph of σⁱA over k. Project by P(a,b)=b−Ya. A vector of unramified coefficients with pole at most one contributes its numerator modulo p to the first layer. On G₁ this projection has matrix (D,−B) stacked, so δ₁=fx.

Here are details justifying the possible numerators at the next step. Use IR70 (9). Write Lᵢ for the projection of Λᵢ to the unramified coordinate and V₁ for the projection of Λ₁∩Z there. Every coefficient π^(b pˡ)/pˡ for b≥1, l≥1 is integral since pˡ≥le. The other positions have integral inputs. Thus g₀(Λᵢ)=Lᵢ+C^(r+c), since the entire integral lattice is present. We need only compute the image of P(Lᵢ) modulo Cᶜ. We have

    L₁=U^(r+c)+p⁻¹ graph(σA),    L₂=σL₁+p⁻¹σV₁,

where the graph on the right in L₁ is taken over U. In the first expansion the constant coefficient of a graph vector reduces to G₀, since multiplication modulo π takes constant coefficients to their product.

The possible residues of pV₁ are precisely the vectors (z,σA z) with z∈H. Indeed P of a lift must be integral. Conversely every such pole has integral discrepancy, which can be cancelled by adding an integral vector in the initial lattice of IR70. This may change the integral part of its unramified coordinate.

For integral elements of V₁ the reduction is contained in G₀+G₁. To see this, write a representative as an initial vector plus S applied to a graph vector plus S applied to p times an initial vector. Take the truncation long enough to keep position one. The graph vector has zero constant residue, since the unramified coordinate after division is integral. Its π coefficient therefore reduces to G₀. Among shifted positions only πᵖ/p can have nonzero constant residue, and only for e=p. Its contribution modulo π belongs to G₁ after Frobenius. The remaining terms outside the unramified coordinate vanish modulo π. As the total vector lies in the graph, the asserted containment follows. All of G₀ is available from the initial lattice.

Consequently the part of L₂ of pole at most one has numerator space exactly G₁+G₂. Indeed σL₁ gives G₂ and the integral graph gives G₁. For the converse σL₁ has no second pole, so any contributing element of V₁ must be integral. The quotient by this part has size |k|^(r−x). The image of the first part has dimension at most r+d−(r−x), since G₁+G₂ has dimension r+d and the projected kernel contains the copy of H in G₁. Hence y=δ₂/f satisfies y≤r+d.

## The second pole

Modulo the entire first layer of Cᶜ, the second pole has image

    z ↦ ((σ²A−A)σz, −Bσz) = (Dσz, −Bσz),   z∈H.

The identity uses (σD)σz=0. This image has dimension at most r−x. In residue degree two the first component vanishes, but the other components can survive. Thus for f≥2,

    x≤u,    y≤min(2r,r+c),    y≤N+min(r−x,t).

The weighted expression is bounded by (p−1)u+v. For r≤N use y≤min(2r,r+c,N+r−x). For r>N use min(r−x,t)≤min(r−N,t)+N−x. In both cases the possible gain costs at least as much in the first term. [Lean](../../formal/RamifiedSquare.lean) checks this numerical implication.

For f=1 the second pole vanishes. We also need the constant slot of the first layer to vanish. For any w∈V₁ write p w modulo p as (z,Az) with Bz=0. The graph vector before S has free constant residue z. Its π coefficient is in G₀ since B₁z=0. Thus the shifted integral terms outside w again reduce modulo π to G₀, now using σ=1. Since g₀ lies in the graph, P(w) is integral and zero modulo π. The contribution of w/p to the first layer therefore has no constant slot. The same is true on L₁. This gives y≤(e−1)c and y≤r since d=0.

## Witnesses

For f=1 take B of rank u. The first layer of L₂ already attains v. For f≥2 write b=(e−1)c. Choose B of rank min(r,b) and D of rank min(r,c), with stacked rank u. This is possible by using identity rows on the first b available columns for B and putting the missing pivots first in D, filling out its rank on earlier columns. Multiply the D pivots by a nonzero trace-zero scalar. Every trace-zero entry lifts as σa−a by finite-field linear algebra.

For r≤c the projected kernel on G₁+G₂ is zero since B is injective. For r≥c this sum is the entire ambient space, so its projected dimension is c+rank B. This proves the first term of v in all cases.

For r>N take the first N columns as separate pivots, one for each row of B and D. For min(r−N,t) additional columns repeat distinct pivot columns with a scalar multiplier λ outside the prime field. For B this is unrestricted. For D choose λ as the ratio of two prime-field independent trace-zero elements, possible when f≥3. In degree two repeat only B pivots. Leave unused columns zero. Each repeated column yields a kernel vector with coefficients 1 and −λ. Applying σ before the stacked matrix produces a nonzero multiple of the dedicated pivot since λ≠σλ. The second pole contributes exactly the required additional dimension. The first layer was already full, so these contributions add.

The [ghost checks](check.py) include p=e=f=2, r=3 and c=1. For π²=2 and a primitive cube root ω, Y=(π,ω,πω) gives (δ₁,δ₂)=(4,6), contradicting the shortcut y≤ec in degree two. Higher ramification and arbitrary depths remain open.
