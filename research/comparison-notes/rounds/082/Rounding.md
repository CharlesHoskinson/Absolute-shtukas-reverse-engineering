# Exact dyadic lengths by rounding

Local deduction pending review from [restricted ranks](Visibility.md). Let e=2^s u with u odd. For m≤u and j=k−1, the normalized single-layer length on an input of length m is

    t_k(m) = 2^(−j) Σ_{a=1}^m round_down_ties(2^j a/e).

Here the nearest integer is chosen and a half-integer goes to its lower neighbor. Thus the limit is m(m+1)/(2e) with error ≤m/2^k. The formula holds for every possible input up to e in tame dyadic extensions and for the length-one image even in arbitrary wild dyadic extensions. Beyond e add the excess length to the value at e when available.

Indeed label the initial valuation basis by a=1,…,m with valuations e−a. At step i write a_i for the representative in {1,…,e} of 2^i a mod e. These representatives stay distinct because reducing a collision modulo u would imply u divides the difference of two labels. A basis of Y_i has valuations e−a_i by induction. Squaring acts nontrivially precisely on labels with 2a_i>e. Their images have distinct valuations. All remaining labels span the kernel and their divided squares have valuations e−2a_i. The combined outputs have distinct valuations e−a_{i+1}, so no cancellations can change the next basis count. This uses valuation independence over the residue field, with no monomial assumption on the Eisenstein relation.

For a fixed label put d_i=1 if 2a_i>e and zero otherwise. Then 2a_i=e d_i+a_{i+1}. Thus 2^j a/e equals the integer with binary digits d₀,…,d_{j−1} plus a_j/e in (0,1]. The rank weights supply this integer plus d_j exactly, including the tie at e/2. This proves the formula.

The hypothesis matters. At e=4, m=2, k=6 the predicted unnormalized rank would be 8+16=24. The actual rank is 16 for π⁴=2 and 21 for π⁴=2(1+π). The two labels collide modulo the odd part. The formula does not extend across that collision.

For e=3,m=1 the rank is the nearest integer to 2^j/3. The remainder after subtracting 2^j/3 alternates forever. Thus restricted images can have nonstationary normalized ranks even at gap one. [IR55](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f3bcdeb37160cb094d38f19b143c85f8e8c29f02/research/independent/57-qwitt-euler.md) proves eventual exact stationarity for the whole adjacent cofiber. [IR57](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f01fbeca63055ff3a7503144b1ab6161f4f7b40b/research/independent/59-wild-smith.md) treats periodic errors for full cofibers at larger gaps. The restricted example concerns a different invariant.
