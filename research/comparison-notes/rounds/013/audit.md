# Audit of the algebraic-choice bound

**Verdict.** Assuming [Order.md](Order.md) and the specified flat-chart normalization, inequalities (1)–(3) in [Result.md](Result.md) follow. One scope clarification matters. The bounded-collection corollary needs polynomial height for **both** rational and bounded-degree algebraic choices. Bounded degree alone does not suffice for that corollary. At any prescribed finite depths the normalized flat values in the U coordinate are p-adic integers by Round 4. Chinese remaindering gives one integer matching every residue, with no polynomial height guarantee. This example does not concern exact matching.

## Root selection and elimination

For (1), first fix the triple, take the optimized N in the result, and impose depth (2R+2)d for that N at each tested prime, or require exact matching. The argument for (2) works for any N provided the depth is sufficient for that N. There is no requirement that one root work simultaneously under a prescribed system of embeddings. The polynomial G and auxiliary F must each be common to the tested primes. G may vary with the triple.

At each prime the first slot of P differs from its flat value by at least the required valuation. Integrality of the other slots and of both first-slot values gives the same error bound on the whole polynomial. The flat evaluation has valuation 2rd+v_p(b) when v_p(b)<2d, since every later term has order at least 2(r+1)d. The strict comparison with (2R+2)d survives even at r=R. The product of p^(2d) over failed primes divides the same nonzero integer b. Thus at most (log J)/2 of the weighted support is lost.

For a good p the minimal primitive factor g of the selected root cannot divide P over the rationals, because P is nonzero at this root. Hence every complex conjugate has nonzero value as well. If e=deg P then I_g = c^(w−e) Res(g,P) is a nonzero integer, also when P is a nonzero constant. The zero polynomial P can occur only if there are no good primes, in which case (2) is automatic and no resultant is needed.

In a finite p-adic splitting extension the minimum coefficient valuation adds under multiplication by normalizing each factor at a coefficient of minimum valuation and reducing. Primitivity gives

    v_p(c) + Σ min(0,v_p(α)) = 0.

Thus v_p(I_g) is the sum over roots of the nonnegative differences v_p(P(α)) − w min(0,v_p(α)). At the selected integral root alone the difference is at least 2md. This argument is independent of whether g splits over the base local field. Reusing g at several distinct primes adds their contributions to log |I_g| without charging its archimedean size repeatedly.

For W=max(H,|α|) the three slots have magnitudes at most 5W, W² and 2W³. Weight w bounds each monomial by (5W)^w. Taking each retained primitive factor only once incurs total degree at most D and product of scaled root heights at most T, since omitted content, leading coefficients and root weights are each at least one in absolute value. These give (2) including repeated or irrelevant factors in G.

## Constants and quantifiers

Using the estimates for K, m and R, the upper bound on log J is at most

    N [log 32 + 6 log(504²·215⁷) + 172 log N].

The constant term is below 304 and log C_F ≤ log J since V≥5. For s≥20000 the unfloored optimization parameter exceeds one and increases with s. Flooring retains at least half. Therefore log J ≤ 0.4s ≤ 1.2h. The right side of (2) is bounded by (6N+1.2) log T ≤ 8N log T. The left side is at least 0.8N²s, giving log T ≥ Ns/10 and (1). The power-orbit variant requires the chain terminating in a reduced line, integral transport parameter and precision of Round 5, with its starting value attached to the selected root. A horizontal pure map alone does not supply this data.

For an algebraic candidate α of degree n and primitive integer minimal polynomial g, log T_g ≤ n(log H + h_abs(α)), using the absolute logarithmic Weil height. Consequently bounded n and h_abs(α)=O(log H) per candidate yield the intended bounded-collection contradiction. For the rational linear factors the exact log contribution is log max(Hv,|a|), so the stated numerical count follows for s≥20000 and A>0. Replacing s by a partial support weight works in (2) and its optimization when that weight is large enough. The conversion to h uses the full stripped product.

## Height conversion

I read [Bugeaud, Mignotte and Siksek, page 16](https://arxiv.org/abs/math/0403046) directly with PyMuPDF in the pixelrag environment. Theorem 9.4's real-field specialization with field degree one has coefficient 1.4·30^(n+3) n^4.5 and multiplier 1+log B_exp, where B_exp is the largest absolute exponent. The modified heights must bound the absolute logarithmic height, the absolute logarithm and 0.16.

After ordering L≤R, if B<H/2 neither R nor H can be prime to 6. Coprimality assigns them distinct primes from 2,3. Hence L is prime to 6, L≤B and B_exp≤2h. In the real degree-one application all bases are positive and the product minus one is −L/H ≠ 0. The rational stripped ratio has numerator and denominator at most B, so log(2B) bounds its modified height. The constants including log 2 and log 3 are below 1.10·10^11 for three bases and 5.87·10^8 for two. When the ratio is one, omit it. The two-base constant still lies below 10^12 log(2B) even at B=1.

It follows that h−s ≤ h−log L ≤ 10^12(1+log(2h))(s+log 2), giving (3). For B≥H/2 one directly has h≤s+log 2. For example h≥10^18 suffices to ensure s≥20000 by (3), since log(2·10^18)<43 and the right side of (3) is increasing there. Using s≤3h gives the stated effective asymptotic. The stronger asymptotic uses the separate ineffective fixed-place input. Neither estimate concerns the physical Hodge minimum.
