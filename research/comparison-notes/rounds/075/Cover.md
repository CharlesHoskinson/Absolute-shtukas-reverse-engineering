# Overlapping Cartier corrections with the proper input retained

Local conditional deduction pending independent review. This concerns the [AP177 §§2–4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md) map. Its source is the proper pushed strict row. Its prescribed normalization is an equality of maps after forgetting support and integrating. Its single total equation on the blowup is D+M E for **one row**. This does not identify all rows of a signed sum with a single log generator. [IR36](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/0045463cb6c0e5f84f68f6917c0ce4f5c1e6c260/research/independent/38-supported-map.md) treats one output equation. We allow different output equations and require just the sum of their integrated maps to agree.

## Test and conclusion

Fix a forbidden row and exponent in [IR35.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/0045463cb6c0e5f84f68f6917c0ce4f5c1e6c260/research/independent/37-branch-periods.md), with source D, raw row C, scalar projection i and modulus M=5^n. Work over its original B and X. Take a finite family of nonempty sets S_b of distinct positive parameters from (1) of IR35, including either sign. Sets may overlap or repeat. Write C_b for the single monic Cartier quotient of the product over S_b. All factors use the same coordinate on X. Assume the following.

1. Each correction is a morphism from K_X(D) to the one-generator support L_b with the twists and shift of IR36 (1), or a cochain operation with the same naturality, linearity and base change on the tests below. Integral scalar multipliers can be absorbed in these maps.
2. Use the Thom, localization and pullback hypotheses of IR36 §§2–3 on these products and their test pullbacks. Assume the generic integral of each output is the sum of its components as in [Trace](../074/Trace.md). This normalization is needed in degree one with the given twist.
3. The **sum** after forgetting support and integrating gives the prescribed strict trace on every localized input idempotent after the cyclotomic base change. In particular equality of integrated maps before localization suffices under the stated hypotheses.

Then such a family is impossible. Even an input row absent from every output cannot be supplied by borrowing other supports. No equality of the individual correction maps with a prescribed transfer is required.

## Proof

On the unit input the outputs give classes β_b in H¹_syn(C_b,Λ(i)) over B, before localization. Restrict each to C if its parameter occurs, and use zero otherwise. These are ordinary ring quotient maps on the Cartier centers, with no assertion of a map of log supports in this direction. Their sum β is an integral class on C.

Now pass to B′ and localize as in IR36 §3. All root labels are defined there. Distinct factors have distinct rational parameters, whose differences are units after inverting five. For any two distinct generic roots z,z′, the difference divides a fixed power of five integrally. Within one block this follows from the cyclotomic differences and the root of five. Between blocks it follows by factoring z^M−(z′)^M. Choose N uniformly large enough that 5^N/(z−z′) belongs to 5B′ for all such pairs.

For **each output root** z use the affine test Z=z+5^N u. The pulled equation is 5^N u times the product of the other differences times a unit. It is regular and retains all vertical factors, with generic quotient the section u=0. The derived pullback of the proper input D is computed by adjoining its monic equation and imposing the coordinate equality. The latter is regular since after inverting five it is a unit on each nonmatching branch and a nonzero multiple of u on a matching one, and the monic algebra is five-flat. This also covers a test centered outside the input block. After localization only the matching input branch, if any, remains.

Consequently the component at z of correction b on a localized input idempotent e_k is zero unless z is the kth input root. Indeed the restricted input is zero otherwise, and the Thom pullback identifies the localized output restriction with this component. This uses naturality before localization as in IR36 §4. It does not pull a localization through an infinite totalization.

At a matching root the component on e_k therefore equals the component on the unit, since the e_k sum to one. The latter equals the generic restriction of β_b to that root. All other terms in the sum of output integrals on e_k vanish. Hypothesis 3 now identifies the kth period of β with the prescribed strict period, simultaneously for all k. Restrict to the simultaneous field of IR35. This contradicts IR35.1.

[CoverTrace](../../formal/CoverTrace.lean) formalizes the finite sum argument. The collapse lemma treats unmatched roots. In noLift the matrix is already restricted to matching blocks, padded with zeros, and the period map is additive on the integral source. The geometry and the period obstruction are inputs.

## Consequences and boundary

On a finite direct sum of proper sources one can precompose by inclusion of the forbidden row. Thus independent inputs and even cross terms between different output groups do not remove the obstruction. At level 25 the root row of contact seven with j=1 in IR35 (3) obstructs multiplication by five when retained with a unit coefficient. At every level the uniform scalar test on all those rows forces the scalar to be zero, by multiplying a hypothetical nonzero scalar by a suitable scalar to reach 5^(n−1). This is a necessity for that family of maps. It does not assert that a marked combination retains a split inclusion of this row.

For the fixed homogeneous value alone there is no right to precompose with e_k. Nor is an arbitrary class for a log chart with several generators known to split through this finite sum. A concrete remaining question is whether such a chart can give an extra period through its intersection terms. The [value calculation](Partitions.md) explains why a single integrated test cannot answer this.

## What a two-generator lift would have to contribute

There is a quantitative necessary test even without a formula for the cohomology of intersections. Write A for the ordinary unit, B₁,B₂ for the two pushed root cochain objects, and E for that of the separate-generator chart. Use the commutative square from A through B₁ and B₂ to E, with its canonical homotopy. Put

    L_i = fib(A → B_i),    L_sep = fib(A → E),
    Q = fib(A → B₁ ×_E B₂).

Here Q is the total fiber of the square, called the intersection term below. All pullbacks are homotopy pullbacks. In the stable category there is a triangle

    L₁ ⊕ L₂ → L_sep → Q[1].

Indeed fib(L₁ → L_sep) is Ω fib(B₁ → E), and the cofiber of L₁ → L_sep is fib(B₁ → E). The induced map from L₂ to this cofiber is the map of vertical fibers of the square, with fiber Q. Taking its cofiber proves the triangle. The first arrow adds the two natural support maps. They agree with forgetting support into A.

Fix any of the rows for which IR35.1(2) excludes the last nonzero multiple, and let 0≤s<n. Suppose x is a map from the proper source K_X(D) into L_sep with twist {i+1} and shift [3] whose integrated map realizes 5^s times the strict map on these localized inputs. Then its image in

    π₀ Map_X(K_X(D), Q{i+1}[4])

has **exact additive order 5^(n−s) if x itself is killed by 5^(n−s)**, and order at least 5^(n−s) in general. In particular a primitive lift requires an element of order M, even when the ordinary scalar value can be matched by a singleton.

To prove the bound, if multiplying that image by 5^(n−1−s) gave zero, exactness after mapping from the proper source would express the corresponding multiple of x as a sum of two single-generator maps. Their integrals would realize 5^(n−1) times the strict map, contradicting the preceding result. The group is killed by M in the finite coefficient category. This proves the asserted order bounds. For M=25 and the contact-seven row the primitive and fivefold requirements are respectively order 25 and order at least five. This is a test of the intersection term in the mapping spectrum. Identifying Q with a shifted twisted pushforward from an ordinary intersection, or replacing the mapping spectrum by its value on the unit, would require a separate argument.
