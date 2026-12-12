# Removing the global extension test from the quartic readout

**Local conditional deduction pending review.** Use [Round 44](../044/Result.md) and [Round 45](../045/Result.md), including their global solvability, reciprocity, marked image and local sign hypotheses. All characters here are continuous with values in ℤ/4 on N, with ramification restricted as there. Write G=H/N. Let ψ be **any** character satisfying

    ψ(sns⁻¹)−ψ(n) = C_s(n)

for the five generators below and all n in N. There is no further extension test on ψ. The answer to the AT-1 scalar problem is the value of ψ on a corrected word.

Use S=diag(−1,1), T=S times the upper unipotent of step two, and A,C,D the three matrices I+4E₁₁, I+4E₂₁, I+4E₂₂. For lifts to H use exactly the projected residues and radical logs in [the transcript](inflate.txt), first line starting with Y. These exist by the image hypotheses. Write [x,y]=xyx⁻¹y⁻¹ and take the list

    R₁=[S,C], R₂=[T,A], R₃=[T,C], R₄=[A,C], R₅=(ST)⁴.
    ξ = γ R₁⁻¹ R₂⁻¹ R₃⁻¹ R₄⁻¹ R₅⁻¹.

Then **Θ(γ)=ψ(ξ)**. Thus value 1 gives ε=0 and 3 gives ε=1. This is a statement about actual Galois words. The projected residues of ξ alone do not evaluate it.

## Why correction is needed

The difference η=ψ−Θ is an H-invariant character of N. For example twice the lower-right entry of (g−I)/8 modulo four is such a character by conjugation modulo two. It sends γ to 2. Thus ψ(γ) can give the opposite answer.

For a relation Rᵢ expand f using Ω from Round 44, starting at the identity with generator values zero, and giving an inverse the value −Ω(g,g⁻¹). Subtract the reference r(Rᵢ) of Round 45. This computes Θ(Rᵢ) since all generator exponent sums vanish modulo four. The five values are 1,2,2,3,0 by [checksum](inflate.py), summing to zero modulo four. It remains to prove for every invariant η that

    η(γ) = η(R₁)+η(R₂)+η(R₃)+η(R₄)+η(R₅).

## Classifying the possible differences

Modulo eight G is the order-eight dihedral group on S,T times three central involutions A,C,D. The [normal form check](inflate.py) enumerates the 64 matrices (ST)^k S^e A^a C^c D^d and checks all 4096 products. Push out H by η to a central extension of G by ℤ/4, equivalently quotient H × ℤ/4 by the graph (n,−η(n)). Use the following 15 binary coordinates.

* The first five are η(X²) modulo two for X in S,T,A,C,D.
* Next take η([X,Y])/2 for SA,SC,SD,TA,TC,TD,AC,AD,CD. These commutators are central in the extension and doubling kills them since the squares are central.
* Last take η((ST)⁴)/2. Conjugating ST by S gives its inverse times the product of the two central squares. Raising to the fourth power proves evenness.

They are independent of lift choices. If all coordinates vanish, adjust the five lifts by central elements to kill their squares. All defining relations now hold, giving a splitting. Equivalently η extends to an ordinary character of H. Such a character kills γ by [the Artin comparison](../044/Trace.md) and [the condition at 89](../044/Kernel.md). Hence η(γ) depends only on the coordinates, and is even by additivity.

Represent the coordinates by factor sets. For the five binary generator characters x take x(g)x(h) in ℤ/4 using 0,1 representatives. For each listed pair take 2x(g)y(h). For the last coordinate take twice the carry in the rotation exponent, namely twice the floor of (k+(−1)^e k′)/4. The first sets are pullbacks of the cyclic carry, the middle sets are bilinear and the last is the carry from lifting rotations to order eight. Each has just its named coordinate nonzero by evaluating the relations. Thus they represent all possible extension classes.

## Local upper bound, arithmetic lower bound

Every such extension receives a lift from H. At either real place a lift of conjugation must square to the identity. At odd primes wild inertia dies in this finite 2-group. For Frobenius F and inertia I the relation FI=I^p F must lift. Changing the central coordinate of I changes the defect by (1−p) times that coordinate, so test modulo gcd(4,p−1). At 3,5,43 the rational Frobenius matrices already fix K and the inertia step is doubled. At 7 and 17 use the two marked embeddings, and at infinity the second is also obtained by the lower shear of step two. These choices use [the local frames](../044/Trace.md). The resulting rows in [inflate.txt](inflate.txt) impose five independent conditions. In the coordinate order above, the first five bits obey S=T=C=0, A=D, and the AD and CD bits coincide. This gives dimension at most ten without requiring sufficiency of local tests.

The [projected calculation](invariant.py) enumerates all 4¹⁰ linear combinations of the dual coordinates of Round 45. Checking conjugation on generators selects 2048 invariant characters. Their relation vectors span seven dimensions. [Three norm constructions](Norms.md) supply three more dimensions and their values on γ. This matches the upper bound, so no omitted place can shrink the span.

Finally [functional.py](functional.py) checks that these ten vectors generate exactly the 1024 allowed vectors and enumerates all 32768 binary linear forms. The [shortest representative source](functional.py) of η(γ)/2 is the sum of the bits SC,TA,TC,AC and the rotation bit. This proves the claimed formula. No minimality beyond this coordinate system is asserted.

The remaining arithmetic problem is to realize a character satisfying the conjugation constraints and evaluate it on ξ. In particular its Kummer representative need only solve the conjugation equations over the eight-division field. No construction of that representative or sign determination is claimed here.
