# A second wild range at depth two

Local deduction pending review. Keep the fixed plane and the notation of [the interval bound](Window.md). Let b be the relative ramification index, write w=D−(b−1) for the wild part of the different exponent. Then at depth two

    E Δ ≤ r(7b/16 + 5w/8).

In particular b≥8+2w suffices for the full degree inequality. This condition uses only relative ramification, independently of how ramified the source already is.

**Tame comparison.** For any odd c≡1 modulo four the [shared bottom argument](../108/Shared.md) bounds the sum of the two top gains by 7r(c−1)/4 in upstairs units. In fact h=(c−1)/2, s=h/2, so hg+st≤3hr/2 by g≤r and g+t≤2r. Add 2hr for the high components. Dividing by four times the upstairs absolute ramification index gives the normalized index change.

**Change the source.** Write L/K for the given extension. For c=1+4bn with n a positive integer, adjoin a c-th root of a uniformizer of K to obtain K꜀, and put L꜀=LK꜀. Both horizontal extensions have degree and ramification index c. Upstairs this follows because the root has valuation b/c in L units and gcd(b,c)=1. Both are tame. The tower law gives the different exponent of L꜀/K꜀ as

    D꜀ = cD+(c−1)−b(c−1) = cw+b−1.

The change from L to L꜀ can only decrease the index by IR71 (18). Hence Δ is bounded by the sum of the changes from K to K꜀ and from K꜀ to L꜀. Apply the tame comparison to the first and [the first-step improvement](../105/Descent.md) to the second. Multiplying by E gives

    E Δ ≤ 7rb(c−1)/(16c) + 5r(cw+b−1)/(8c).

Let c tend to infinity. Comparing with rD/2 gives the stated sufficient condition. No compositum is needed in the definition of the original degree. The estimate alone does not settle small wild indices, for example b=2 and D=2 over a deeply ramified source.

[Wild example](wild.py). Let π²=2 and z¹⁶=π(1+z). The relative polynomial is Eisenstein and its derivative has valuation 16 upstairs. The absolute index is 32 and w=1. The general interval bound 7/16 exceeds the charge 1/4 for a line. The auxiliary comparison gives 61/256, below the charge. The actual drop is 1/16 for the charts (π) and (π,2+π)ᵀ. The script substitutes the exact power recurrence z³²=2(1+z)² into the IR70 projected ghost calculation. Chart coefficients modulo four suffice because the order contains four times the full integral ghost product at depth two.
