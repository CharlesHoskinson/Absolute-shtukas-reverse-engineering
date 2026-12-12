# A real quadratic obstruction to full primitive support

Local deduction pending review. Assume the ordinary scalar-extension setup and metrics in [round 91, Separation (1)](../091/Separation.md), including its use of the IR62 descent and IR64 extraction arguments. The full-support ordinary comparison cannot have uniformly sublinear signed cost.

## Family

For positive odd s let G=(36s³+9s+1)/2, n=G³ and x=(√n+√(n+1))². Since n(n+1) lies strictly between consecutive squares, x has degree two. Its conjugate is its inverse. In the [reciprocal notation](../091/Reciprocal.md), a=4n, b=1 and c=4(n+1). Thus h=(9/2) log s+O(1) and Γ=rad((2G)) in the ring of integers. Put A=sf(G), C=sf(n+1), D=AC, and Δ=disc Q(√D). The two factors of D are coprime. The key is the repeated factor

    4(G³+1)=3(G+1)(1+3s²)(12s²+1)².

Hence C≤288s⁵. No assertion about the frequency of squarefree cubic values is needed.

## Trace dual

Write r=rad(2G) in the integers. Let Q be the product of the ramified prime ideals over primes dividing r. Prime factorization gives ΓQ=(r), since ramified primes occur twice in (r) and once in Γ. The quadratic codifferent is (1/√Δ), hence Γ*=Q/(r√Δ). This uses the ordinary trace pairing, as in Dual, lines 25–36, with no division by the field degree.

Write a nonzero element of Q as (u+v√D)/2 with integral u,v. Every odd prime dividing A divides u by reduction at its ramified prime. Thus u≠0 implies |u|≥A/2. Otherwise |v|≥1. The sum of squared real embeddings is (u²+Dv²)/2. This yields

    λ₁(Γ*)² ≥ min(A²,D)/(8r²Δ) ≥ 1/(128 rad(G)² max(1,C/A)).

Here Δ≤4D and r≤2 rad(G). For each exponent e≥1, 2≤e+(e mod 2), so rad(G)²≤GA. When C≥A the denominator factor rad(G)² C/A is at most GC≤6624s⁸. When C<A use rad(G)²≤G²≤529s⁶. Consequently log λ₁≥−4 log s−O(1).

## Consequence

At every level and after any ordinary finite scalar extension, a map with positive primitive weight fraction ρ has signed cost

    L ≥ h + log λ₁ − ½ log(2/√3) + ½ log ρ
      ≥ h/9 + ½ log ρ − O(1).

Thus even fixed positive lower support density is impossible for L=o(h) or a sublinear upper bound. Such a bound would require ρ≤exp(−(2/9−o(1))h). This leaves sparse support, the IR65 rational-order maps and the arithmetic degree inequality open. The obstruction is specific to this source and metric. No external height inequality enters it.

[Lean](../../formal/OrdinaryBarrier.lean) checks the polynomial factor, trace metric identity and log budget. The field, ideal, slope and support arguments above remain handwritten. [Finite checks](check.py) use 500 parameters with both dyadic discriminant types and a wrong-sign control.
