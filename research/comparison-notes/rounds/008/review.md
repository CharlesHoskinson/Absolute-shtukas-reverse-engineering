# Internal review of round 008

**Verdict.** I found no defect in the stated restricted bounds or counts. One sufficient condition can be weakened. The review assumes the geometric identification and archived enumeration. It does not establish uniform separation or reprove the CM identity.

## Arithmetic and height

I compared the arguments with Brox snapshot 3185b14c, arithmetic-hodge-extension files 07 (AHE14), 10 (AHE20) and 13 (AHE25). With u = d_H j the two grid conditions give precisely the progression of step M, including the effective dyadic factor. Substituting u = H modulo d_R in the first polynomial **after dividing out 8** gives H². Substituting u = 0 modulo d_H in the second **after dividing out 2** gives R². Thus equality to either signed square contradicts coprimality, even for an even obstructing modulus. This does not exclude K or −K itself being square. AHE20's three pairwise coprime gcd factors give exactly the lift-dependent strengthening claimed.

For either choice of moduli, A ≤ max(8LH,2R) ≤ 2H² on I. The two nonzero multiples imply J² ≥ A−|K|. Subtracting at most |K|/2 from H|J| leaves the stated margin under |K| ≤ A/4. Taking the geometric mean of 8d_L d_H and 2d_R gives 4√M. The raw period area 4K_ell K_c/H and fixed dyadic normalization give 2h_F = log H + O(1) on this compact interval. Consequently the powers of H in the three bounds are −1+β/4, −(1+θ)/2 and −1+ε, agreeing with the three stated δ values. The middle bound is individual unless the minimizing lift satisfies the hypotheses.

## Analytic checks

The CM value matches AHE25. Substitution gives 4H²(f−u/H) = −HJ−cK, including the sign. From AHE14's derivatives, the coarse bound first gives f' ≤ 10/7, then q < 1/6 gives 4f'−1 ≤ 1+2(1/36+1/16)·64/7 < 11/4. The lower bound exceeds 1+8/(10√3) > 1.46. Dividing by the indicated bounds on t₁−t leaves the claimed interval.

Differentiating f' gives the displayed f'' because 2q−D' = 2f−1. All three terms are negative. On the left subinterval, q ≤ 0.1214 + 0.02258/2 < 0.133. The AGM enclosures round in the correct directions, and band.verify_constants() reproduced them. The lower curvature bound gives the factor 0.375 after integration and division by the interval length. On the right, q ≥ 0.1213−(0.2−0.17157)/2 > 0.1, and 1.625/5.66 > 0.28. No estimate at the irrational anchor itself is required for rational t.

## Progression and checks

For each archived triple I used a recorded interior lift as representative, independently of the inverse in check.py. Sort HJ+aK and HJ+bK as X ≤ Y. For P = 4HM and i = floor(X/P), the exact distance of [X,Y] to the lattice is max(0,min(X−iP,(i+1)P−Y)). This handles negative K, wraparound, and intervals spanning multiple periods. Dividing by 4H² matched band.lower and every rational entry in certificates.tsv. All 229 interior rows satisfy the grid conditions. For each triple 22/7 times its certificate lies below every archived lower endpoint. The complete progression argument itself includes exterior lifts.

I reran check.py in a capped scope and reproduced all reported counts including 79,808 eligible triples and 90 square absolute norms. I invoked band.py functions without running its file-writing main. The checks use the archive as supplied and do not establish its completeness.

**Optional improvement.** The simple test can use |K| ≤ Hm instead of 2|K| ≤ Hm. Indeed |HJ+cK| ≥ Hm−|K|/2 ≥ Hm/2. This preserves πm/(8H) and covers 163 of the 186 triples in the archive, up from 147. The stronger hypothesis in the note is valid.

## Formal scope

I inspected formal/CMSeparation.lean and the supplied lean.txt without rebuilding. The two exclusion theorems take explicit Bézout and divisibility inputs. The polynomial identities and cancellation lemma are present. The real lemma band_bound takes a pointwise midpoint lower bound as a hypothesis and subtracts the radius. Constructing that hypothesis from the lattice distance, taking the nonnegative part, quantifying over the progression, proving the analytic interval and translating to the physical size remain paper arguments. The file does not formalize a global Hodge separation theorem.
