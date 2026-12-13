# How large can the extra index of a fixed plane be?

**Proposed answer to [IR75, question 1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/checkpoints/CP-IR75-diagonal-closure.md) over unramified fields.** The proof below awaits independent review. Fix the same rank-r plane in dimension n on every ghost, over the unramified extension of ℚₚ of degree f. We maximize the extra index Eⱼ in [IR70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/72-qwitt-filtered-planes.md), not the total height. One plane attains the proposed maximum simultaneously at every depth j.

## Formula

Put m=min(r,n−r). If m=0 the answer is zero. For each pair (d,t) in the list below, divide at by d with quotient q and remainder b. Its contribution to C(a) is d q(q−1)/2 + qb. Sum with multiplicity. Then

    max Eⱼ = f Σ_{a=1}^j φ(p^(j−a)) [am − C(a+1) + C(a)],

where φ is Euler's totient. Use the first applicable case.

1. For n≥fm take m copies of (f,1) and n−fm copies of (1,0).
2. For n≥(f−1)m take fm−n copies of (f−1,1) and n−(f−1)m copies of (f,1).
3. For n²≤fm(n−m) use just (n,m).
4. Otherwise compute the list for dimension fm−n and smaller rank (f−1)m−n at the same f. Replace each (d,t) by (f(d−t)−d,d−t). Keep zero-rank terms until this replacement is complete.

For example, at p=2, f=5, n=27, r=11 the costs for a=1,…,5 are 0,0,6,17,29. The weighted increments give 5(4·11+2·16+22+32)=650. Run `python3 -B maximum.py 2 5 27 11 4` here. The [calculator](maximum.py) assumes a prime first argument.

## Why the cases suffice

[Balance](../114/Balance.md) proves duality, the bound by cumulative pole costs and the first two cases. They exhaust f≤3. Each block contributes Σ_{h≥1} max(at−hd,0), exactly the quotient formula above. [Reflection](../116/Reflection.md) proves the remaining positive-discriminant case by supporting inequalities and a quotient construction. Its recursion decreases the smaller rank. At equality divide n,m by their gcd. The coprime factors m and n−m each divide n², so both are one. Thus f=4 and copies of (2,1) give the single-block cost by [the degree-four argument](../115/Four.md).

In the strict negative case the balanced cost is a universal lower bound on cumulative cost. To attain it, first divide out the gcd. [The flag construction](../117/Flags.md) lifts a flag in rotation position relative to Frobenius to a plane attaining this cost at every step. Direct sums restore the gcd. The finite certificate table in that note can now be dispensed with.

Indeed, [descent](../118/Descent.md) reduces rotation existence to degree five by decreasing the dimension or the field degree. At degree five the [four-cycle cut](../119/Cut.md) and [five-cycle construction](Five.md) cover complementary intervals. Both leave a smaller rotation of negative discriminant, so induction finishes. In the example above a four-cycle cut alone would leave a seven-cycle. The five-cycle construction leaves rotation by one in dimension two.

## What to review

Check the double-descent branch and the surviving order in [Five](Five.md), then the high-space argument in [Flags](../117/Flags.md) and the transfer of pole bounds in [Reflection](../116/Reflection.md). [Lean](../../formal/FiveCut.lean) verifies numerical parts of the last cut. The general flag and lattice arguments are written proofs. [The replay](check.py) tests finite examples.

[Squarefree levels](../113/FixedRanks.md) also treat ramified places at depth one. For ramification index at most p, see [the depth-two argument](../121/Square.md). General ramified powers remain open. Maximizing this local term gives no control over the height of the maximizing plane and leaves the global comparison open.
