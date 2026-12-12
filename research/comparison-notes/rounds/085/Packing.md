# A product-formula packing bound for triples over a varying field

Local proof pending review. Let F have degree d. Use one representative a+b=c of each projective point with abc≠0. Divide the three principal fractional ideals by their common fractional ideal to get pairwise coprime integral ideals I_i. Write |I|=log NI/d, h_i=|I_i|, and h for the projective height using the maximum norm on the three entries. Thus h_i≤h. At each embedding σ let M_σ and m_σ be the largest and smallest coordinate magnitudes. Then

    (1/d) Σ_σ log(m_σ/M_σ) ≤ Σ h_i − 3h + log 2.

Indeed the middle magnitude is at least M_σ/2. For each i the mean log ratio of its magnitude to M_σ is h_i−h by the product formula.

Fix three integral divisors D_i | I_i, common to a packet, write S=Σ|D_i|, and assume h≤H, Σ h_i−h≤B throughout. Then the number in the packet is at most

    exp(d (max(0,B−S) + O(log(H+2)))).

For each archimedean place record the indices of the maximal and minimal coordinates (different, with ties broken consistently), and n_v=floor(log(M_v/m_v)). With standard weights d_v=1,2 the sum Σ d_v n_v is at most 3dH. Stars and bars gives at most (C(H+2))^d records with an absolute C. In each record use the affine coordinate z_v given by the minimum entry divided by the maximum entry. Different embeddings can use different pairs.

For distinct points P,P′ the determinants of corresponding pairs equal a single nonzero Δ up to sign by the three-term relation. At every finite place, after removing both common ideals, the determinant is divisible by the product of the three D_i. Indeed for each contributing prime take a pair containing its prescribed coordinate. Consequently

    (1/d) Σ_v d_v log |z_v(P)−z_v(P′)| ≥ S − h(P) − h(P′),

with v archimedean in this sum. To get a bound involving Σ h_i−h of just one point, also partition the height h into unit intervals. The means of −n_v are at most Σ h_i−3h+1+log 2. Cover each disk or interval of radius exp(−n_v) by cells of diameter at most exp(−n_v−L), with at most C exp(d_v L) cells, L=max(0,B−S)+5. Two points in the same product cell would give a mean log distance at most B−2h(P)+1+log 2−L, strictly below the preceding lower bound. Counting cells proves the claim.

In particular fix all prime powers of multiplicity ≥2 in the three ideals, retaining their exact exponents. If r_i=|rad I_i|, R=Σr_i, and t is the total normalized log radical of these repeated factors, then Σ h_i−S=R−t. In a unit height shell this bounds the remaining count per choice by exp(d(max(0,R−t−h)+O(log(H+2)))) with the parameters binned to bounded accuracy. This last form accounts for large archimedean imbalance and does not require principal primitive ideals.
