# Dyadic degree under arbitrary extension of an unramified base

Local proof pending independent review. Use the fixed plane, q-Witt order and Parseval metric of [IR70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2ab6dc6eb5b0e9c689363c0e5d5f3459f2826db5/research/independent/72-qwitt-filtered-planes.md) and [IR71](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/6259b9576340eca1c48ffa724b8e9a06ccec6d1c/research/independent/73-absolute-planes.md). This removes the independence hypothesis in [the first argument](../103/Orbit.md).

**Theorem.** Let K be unramified over ℚ₂, W an arbitrary rank r plane in Kⁿ, and K′/K any finite extension. Write e,f for the absolute ramification index and residue degree upstairs, f₀ for the residue degree downstairs and d for the exponent of the relative different in uniformizer units. For j≥1,

    0 ≤ E_j(K)/(f₀ 2^j) − E_j(K′)/(ef 2^j)
      ≤ (1−2^(−j)) r d/(2e).                                      (1)

The upper coefficient is attained for independent residual translates through j and tame extensions, also for those with d=e. Globally, if F is unramified above two, the full degree in IR71 cannot increase under any finite scalar extension at any level. At a dyadic completion the net loss before place weights is at least r d log(2)/(2e 2^j). For a level odd at two there is only the discriminant charge. The odd primes follow from IR71 (18). The base may be ramified at odd primes.

## The price of overlap downstairs

Let U be the maximal unramified integer ring upstairs, C the ring of integers upstairs and φ arithmetic Frobenius on U. We can enlarge the unramified base to U without changing the normalized index by IR71 (18) with zero different. Work first over U. Set P=2^j−1, B=E_j(U)/f and H=E_j(C)/f, writing a ring in place of its field. Let g_a be the increase in dimension when adding the reduction of φ^a W to the span of the reductions of W through φ^(a−1)W. Use saturated frames throughout. Set

    G = Σ_(a=1..j) 2^(j−a) g_a.

We claim

    B ≤ rP,             G ≥ 2B−rP.                                (2)

Use IR70 (4), with B₀=Uⁿ and B_a=φ(B_(a−1)+½(B_(a−1)∩W)). Each step increases length over U by r, as intersection with the plane is saturated. If L=W∩Uⁿ and s_a is the length of (B_a∩W)/L, the projected length is ar−s_a. Write φ_h for the degree of the cyclotomic polynomial at 2^h, including φ₀=1. IR70 (2) gives

    rP−B = Σ_(a=1..j) φ_(j−a) s_a.

The lattices B_a are increasing by induction. B_a contains half the sum of the translates of L from 1 through a. The intersection of their residual span with the reduction of W has dimension r−g_a, since shifting the consecutive span by φ preserves dimension. Each independent vector in this intersection lifts in L, and its half belongs to B_a because B_a contains Uⁿ. Thus s_a≥r−g_a. Since 2φ_h≥2^h, (2) follows.

## Counting the available scalar directions

Use [the scalar image calculation](../103/Orbit.md) with c=ceil(e/2). Write M_i=M_i(C). For each 1≤i≤j take the image I_(i−1) of F from M_i in M_(i−1)/2M_(i−1). Filter by the images of V^(i−1−h) M_h, from h=0 through i−1. Let D_(i,h) be the corresponding graded subspace in the top coefficients (C/2)⊗O_h. Lengths below are dimensions over 𝔽₂ divided by f. Here O_h=ℤ₂[ζ_(2^h)] and the tensor is over ℤ₂.

The proof of (2) in Orbit shows that the top kernel in I_k is contained in V I_(k−1). Since V is injective modulo two, iteration gives

    (U/2)⊗O_h ⊆ D_(i,h) ⊆ span over U/2 of 1,π²,…,π^(2c−2) tensored with O_h.

Indeed the lower inclusion follows because F is onto on the unramified order by the Frobenius lifts of coefficients and powers of q, and the filtration restricts to it. For the upper inclusion use the top image calculation after iteration. Consequently if b_(i,h)=c φ_h−dim(D_(i,h))/f, then b_(i,h)≥0 and the scalar bound of Orbit gives

    Σ_(h<i) b_(i,h) = c 2^(i−1) − L_(i−1)/f
                        ≤ (c−e+d/2) 2^(i−1).                    (3)

The subspaces can be smaller on the deepest layers. We only use their total deficit for each i.

## Project before summing

Choose a split quotient Π:Uⁿ→U^(n−r) with kernel L. Project every ghost of M_j^n by Π. Filter the image in descending order of ghost level, keeping only elements zero on higher layers. Denote its h-th projected lattice by R_h. This contains 2^(j−h) times the full quotient lattice by V and top surjectivity. The sum of lengths of R_h above those baselines divided by f is H. Indeed projection on all ghosts has kernel T_j. The ambient order has colength efnP, while the baselines have total colength ef(n−r)P, using Σ_h (j−h)φ_h=P. Subtraction gives the assertion exactly.

In R_h the unramified order already supplies its own projected lattice. Its total contribution above baseline is B, by the same identity. These vectors use only the constant coefficient in the U-basis 1,π,…,π^(e−1) of C.

For each i>h put a=i−h. Every element of D_(i,h) is represented by the top of z∈M_h modulo two such that for some x∈M_i,

    F x = V^(a−1) z.

In fact the filtration first gives this equality modulo 2M_(i−1). Subtracting V of the error divided by two from x makes it exact, since FV=2. Multiply x by a lifted column of L whose successive ghosts are its Frobenius translates, then apply V^(j−i). The top at i projects to zero, intermediate ghosts vanish and the contribution at h is

    2^(j−h−1) times the top of z times Π of the a-th translated column.

For fixed h, take a in increasing order. Choose g_a columns whose projected reductions enlarge the previous span by g_a. Their union is independent over the residue field, hence remains independent after extending to the free coefficient modules with the cyclotomic factor. Discard constant coefficients by projection to the positive π powers modulo two. This kills the unramified contribution and costs exactly φ_h per scalar direction in normalized dimension. The new elements are measured in the single layer immediately above baseline, so they give a lower bound without assuming that other projected elements split. Equivalently, quotient R_h by the baseline and the unramified image and restrict to the span of these new classes. Any relation there vanishes on every positive π coefficient at the indicated precision.

Summing gives

    H ≥ B + Σ_(h<i≤j) g_(i−h) ((c−1)φ_h−b_(i,h))
      ≥ B + (c−1)G − r(c−e+d/2)P.                                (4)

Here Σ_(h=0..j−a)φ_h=2^(j−a). Charging each b_(i,h) by at most r is what permits use of (3) even in the wild case.

By (2) and (4),

    eB−H ≤ rdP/2 + (2c−e−1)(rP−B) ≤ rdP/2.

This is (1) after normalization. Nonnegativity is IR71 (18). Sharpness follows from Orbit, where the scalar inequalities are equalities in the indicated cases. The result leaves ramified dyadic bases and planes varying between ghosts untreated. It gives no global upper bound for the cost of the moving comparison.
