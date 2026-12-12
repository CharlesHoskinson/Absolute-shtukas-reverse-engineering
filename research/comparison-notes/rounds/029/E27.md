# RA198 — Independent tangent-root and sparse-primitive audit of the exact prescribed boundary

E-035 / AT-17, CP-E27. Main CP080 adb70887a6a3c0533b3d169d1b91439bb3ed592a; start A42 adc4c6d2b8c97064f58e08ff07bff316e123d017. During this computation A independently published CP-A43 36349a876d18607f906ea2a5fc79bfbfb010cde9 (A238–239), and CP-A44 bd7a3fe31397eece725adf5ec09abcc1f6fed639 (A242). Credit A for the exact prescribed boundary vanishing and the sharper next-digit test. This note gives a genuinely different elementary eighth-root construction, verifies the candidate selection on all mod-32 lifts, and independently reimplements the finite Artin arithmetic using CB106's sparse primitive. It uses the actual A210, A205, A223, A230 and A234 defining-system/duality inputs, and A43's marked leading Tate formulas at the bad places. It is not a new unconditional proof of all those earlier results or an independent construction of the stable-basis lifts.

## 1. Two actual eighth roots from tangent halving, without the cyclic isogeny calculation

Use the actual fixed Legendre fiber y^2=x(x-1)(x-lambda), lambda=96/215, mu=1-lambda. Let the marked compatible A_8,B_8 and their halves A_16,B_16 be the points of A210/A218/A43. Choose i and sqrt2 as in A234, and zeta_8 with zeta_8^2=i and zeta_8+zeta_8^(-1)=sqrt2. The good-prime reductions at 2857 fix these values (i=896, sqrt2=200, zeta_8=1133). The actual signed quartic parameters are lambda^-1 and mu, with fourth roots f_0(A_8)^(-1) and f_1(B_8).

For a point P=(x,y) at which the indicated expressions are defined, let m be its tangent slope and let f_j(P)=m-y/(x-e_j), where the roots e_j are 0,1,lambda. These give exactly A210's f_0,f_1 and the analogous third-root function. Write Q=2P. The following two elementary identities hold:

    f_j(P)^2=x(Q)-e_j,
    x(P)=x(Q)+sum_(j<k) f_j(P) f_k(P).

Indeed F(X)-(y+m(X-x))^2=(X-x)^2(X-x(Q)), where F is the monic cubic of the elliptic equation. Evaluate at e_j for the first identity. For the second, put a_j=x-e_j; then y²=prod a_j and m=(y/2)sum 1/a_j, so the pairwise product sum of the three f_j is 3x-sum e_j-m². The doubling abscissa is m²+sum e_j-2x. All denominators in these formulas are nonzero at the actual marked eight- and sixteen-division points.

At P=A_8 set a=f_0(P), b=f_1(P), c=f_lambda(P). Since x(2P)^2=lambda, a²-b²=1 and c²=-a²b². There is a specified sign eps in {+1,-1} with c=eps i ab. The preceding identity gives

    x(P)=a(a+b)(1+eps i b)
        =a (eps i/2)(a+b-eps i)^2.

The last equality uses (a+b)^2-1=2b(a+b). Define

    S_lambda=zeta_8^eps (a+b-eps i)/sqrt2,
    w_lambda=S_lambda/f_0(A_16).

Thus S_lambda²=x(A_8)/a, and the doubling identity gives w_lambda²=1/f_0(A_8). In particular w_lambda^8=lambda^-1 with the actual signed quartic root, in the actual E[16] field.

At P=B_8 interchange the first two functions: a=f_1(P), b=f_0(P), c=f_lambda(P). Here b²-a²=1 and c²=a²b² because x(2P)=1+s, s²=mu. Write c=eps ab. Then

    x(P)-1=a(a+b)(1+eps b)=a(eps/2)(a+b+eps)^2.

Choose sqrt(eps) to be 1 for eps=+1 and i for eps=-1, and define

    S_mu=sqrt(eps)(a+b+eps)/sqrt2,
    w_mu=f_1(B_16)/S_mu.

Thus w_mu²=f_1(B_8), and w_mu^8=mu. Again this is an actual root of the correct signed parameter. These formulas are rational functions of actual division points and specified roots of unity, not arbitrary local selections of eighth roots.

The exact finite-field construction of their Galois action uses the actual good reduction 2857. Both A_8,B_8 are rational in the pinned residue field. Their four halves are defined over its quadratic extension: the Frobenius fixes E[8], and the square of a matrix congruent to identity mod 8 is identity mod 16. Choose the compatible halves by the usual halving formula; the checker obtains, in the specified quadratic field coordinates,

    A16=((2721,503),(505,762)),
    B16=((1269,1931),(928,720)),
    w_lambda=(0,1322), w_mu=(0,2349).

All 256 points in their span are distinct, and doubling gives exactly the pinned A8,B8. The nonzero prime-to-2857 torsion points and roots of unity lift uniquely in the unramified good reduction field with those coordinates, by finite etaleness. For each of the 2048 allowed marked mod-16 elliptic matrices of CB77, apply the above rational functions to the transformed points, with the actual determinant action on i,zeta_8,sqrt2. Their quotients are actual eighth roots of unity; their residue values therefore determine them exactly. The script verifies every quartic phase and 10,240 generator cocycle identities. This gives both Kummer coordinates modulo eight on the full actual elliptic mod-16 image, not just necessary local characters.

This construction is different from A238's cyclic 2-isogeny chain. Its lambda root can differ from A43's Lambda8 by a sign only, since their squares are the same actual signed quartic root. Changing that sign is immaterial for the final normalized compact-support evaluation, as explicitly checked in the dropped-offset test below. No separate class group assumption is used.

## 2. Candidate selection on all mod-32 matrices

Keep the exact A210 doubled strict representative x=2 beta, not beta. The two actual possible cases with the signed quartic parameters (-,+) are cases 2,3 in the A41 arrays. In the 16-element module P of A230 write

    Y=X_4/2 mod8,    Z=X_0/2+(X_1+X_2)/16 mod2

for the projection of x's coefficient. (Z here is the projected cochain, not the row coordinate in RA195.) A210's six actual radical translation steps are (2,4,4,1,1,1), in parameter order 2,lambda^-1,mu,3,5,7. Direct substitution of the two published arrays gives the following projected translation values:

    case2: (0,0),(4,1),(0,1),(0,0),(0,0),(0,0);
    case3: (0,0),(4,1),(0,1),(0,1),(0,0),(0,1).

Consequently Y depends only on the actual lambda^-1 coordinate mod8 and the elliptic matrix. Z depends on the lambda^-1 and mu coordinates mod8, and in case3 additionally on the binary Kummer characters of 3 and 7. We may choose compatible 32nd and higher roots above the two actual eighth roots just constructed, since their squares are exactly the quartic roots of the chosen signed parameters. Remaining coordinate differences at multiples of the displayed steps act by the actual translation vectors. No independence of the full radical fields is assumed.

Use A234's Gauss coordinates R,L, second digits R1,L1, and the actual row/column product signs in the same E[8] frame. In particular their products have the fixed values (954,1087), (1026,309) at good reduction; the checker recomputes these. With chi_A=chi_lambda, chi_B=chi_mu, chi_S=chi_-1, chi_C=chi_A+chi_B+chi_S, A234 gives the actual difference characters

    chi_alpha=(Y-L)/4+L1+Tcol+chi_A chi_C,
    chi_beta=R1+Z+Trow.

Apply the literal primary arrays to every allowed mod32 elliptic matrix, inserting the two actual eighth-root coordinates of §1 and zero in the unrelated higher radical translations. These are exact finite checks on all 32,768 matrices in EACH case, not a check only on one lift of each mod16 matrix. The result is

    chi_alpha=chi_-1+chi_2+chi_mu in both cases;
    chi_beta=0 in case2;
    chi_beta=chi_2+chi_3+chi_7 in case3.

Here the last two characters in the case3 formula are the translation contributions just displayed (the test checks the remaining character chi_2). This proves, on the pinned A234 necessary candidate theorem, that with our explicit compatible eighth-root normalization the actual case is 3: case2 has no trivial beta character in its necessary set (its beta squareclasses are ±17,±42). In case3 the normalized actual pair is exactly

    alpha=-51170, beta=42, gamma=1.

Here lambda and mu have squareclasses 1290 and 25585. The gamma assertion is also the explicit Hilbert correction table A234. This independently determines the normalized pair without the good-prime-41 trace test of A43. It does not assert that every other original choice of higher root normalization has the same candidate labels; the actual fine pairing is unchanged by the allowed choices of strict long generator and root normalizations. In particular the existence and correct normalized frame of the actual arithmetic group map, and the A210 global cochain and A234 cochain laws, are retained as pinned inputs.

## 3. Sparse binary primitive and exact tame evaluation at the four actual places

Use CB106's two-pair Steinberg primitive for this precise candidate. Put

    x1=16807/14620,   1-x1=-2187/14620,
    x2=17/42,       1-x2=25/42.

In the 49 ordered squareclass tensor coordinates the residual J of A234 differs from the two Steinberg tensors by exactly the swap of chi_lambda and chi_42. Thus

    xi=h_(x1)+h_(x2)+chi_lambda chi_42

is an actual global binary primitive of J, with the pointwise product convention of CB106. We verify its finite tensor identity and use actual globally compatible square roots. Put r=x(A4), s=x(B4)-1. For the four rational square roots in these two Steinberg primitives choose

    sqrt(x1)=(49/34)s,
    sqrt(1-x1)=(27/(4*7*17)) i sqrt2 s sqrt42,
    sqrt(x2)=(215/168) r s,
    sqrt(1-x2)=(5/42) sqrt42.

Their squares are the indicated rational S-units, using r²=lambda and s²=mu. These formulas tie the signs of the norm pair to the actual elliptic division frame; they do not choose independent roots at the four local places. The choice of sqrt42 can be made with either sign, since flipping it in the two pairs changes the sum by the quadratic character chi_lambda, which is zero at each actual Artin argument rec_p(mu). To see this directly, the root-sign dependence of h_x is epsilon_r chi_(1-x)+epsilon_t chi_x, by CB106's defining conjugation formula. For sqrt42 the sum is chi_(x1)+chi_(x2)=chi_lambda. Likewise the sign of the final square root w with w²=1+sqrt(1-x) is immaterial. All roots and norm fields are unramified outside the original S. No additional auxiliary primes or local independent nullhomotopies are used.

For reproducibility, the separate checker check_e27_steinberg_local.js also evaluates the 22 distinct sparse Steinberg pairs of the whole original candidate list on the four actual tame Artin words. This uses finite residue fields of degree four, exact valuations, and all eight root-orientation alternatives. It is a conditional sign table for the other candidates, not a proof of their simultaneous global realizability. The decisive selected-case audit below instead fixes the actual square-root relations just displayed.

We use A43's actual marked leading Tate formulas for r,s,delta00,delta10 and the actual column product v0, and the inverse eighth-root leading Lambda8. These geometric leading computations are pinned proof inputs; we checked their square relations and independently check the resulting eighth-root action against §1 at every surviving local configuration. In particular the formula uses the inverse of the canonical local lambda root, not a fresh least-positive residue root of lambda^-1. In the tame leading monomials the root of unity zeta_8 is oriented by the actual odd Kummer orientation, so the i and sqrt2 signs agree with the good frame. The actual words are

    F^v I^k,  (v,k)=(-1,-4),(1,1),(1,0),(-1,-60)

at p=5,7,17,43 respectively. They are the Artin arguments of A235 including the uniformizer self-pair. The local half-nome normalization has the actual leading t/p units from A210. The omitted 2,3,infinity terms are zero for an exponent-eight character as in A235.

The independent implementation works in F_(p²) with primitive H satisfying H^(p+1)=G (G is the primitive rational residue generator), and represents leading monomials by integer exponents in eighths of t,H. All conjugations of tame monomials are exact integer modular operations. At equal valuations requiring a sum of leading residues, the addition is in the actual F_(p²), and a cancellation uses the known norm product and its noncancelling conjugate. In particular it never guesses a coefficient after leading cancellation. In this computation the sums involve actual quadratic leading residues and the indicated roots; no higher p-adic approximation affects the prime-to-p root-of-unity signs. The checker verifies the exact square relations and every sign equality.

The scalar formula f=F0+4(Theta+xi) mod8 from A234 is used with the same actual row/column product choice; at rec(mu), chi_lambda=0, hence Theta=h00+Z. The target-indexed h00 sign is evaluated using g(w10)/w00 when chi_mu=1, with w10=v0/w00. That product sign is not free. Both local matrix-frame cosets and every odd orientation mod32, with the actual lambda eighth offset and allowed mu quartic offsets, are tested. Impose the A210 quartic congruences, actual p5 offset condition, and the actual normalized alpha,beta character values. Every actual embedding is included by A43's frame reduction and the pinned leading-root formulas; no converse that arbitrary combinations are global is required. The exact primitive equation for the doubled strict representative is solved modulo32 on the two generators and substituted at the actual Artin word. The Artin row t(g) is computed from the actual mod128 matrix. The script independently checks by modular row-span solving that it kills the entire invariant kernel and checks the effect of every ignored offset by the exact original translation vector. In particular no choice of a particular local trivializer or ignored high radical offset changes the paired value. It also checks the actual eighth-root lambda phase using the independently computed tangent-function map, rather than only testing the quartic congruence.

The result with this **different global binary primitive** is:

| p | configurations | q_p(rec_p(mu)) mod8 |
|---:|---:|---:|
|5|16|1|
|7|8|6|
|17|16|4|
|43|8|5|

The sum is 16=0 mod8, exactly. A43 uses a different explicit primitive and obtains (5,6,4,1); the difference (4,0,0,4) has total zero, as required by global reciprocity for the difference of the two primitives. The singleton result does not rely on an assumed independence of local orientations. A prior exploratory enumeration of the sign of the Weierstrass y-scaling without the actual A234 character constraints gave a false extra ambiguity at 5; it is not used. Only the complete normalized constraints above are used for the reported values.

## 4. Independent replay of the second, order-eight 119 pairing and exact vanishing

Use the actual strict order-eight representative of A205/A239 with the inclusion into T/128,

    z=16(m0 kappa8(-119)+2 m0 kappa4(64715)
          +2 m4 kappa4(540)+4 m2 chi_lambda).

Keep A239's actual scalar contraction and primitive from 160²-25585=15; the independent local evaluator uses sqrt25585=215s and the matched sqrt540=6sqrt15. It verifies the actual local strict primitive equations modulo128, the full Artin row annihilation of their invariant kernels, and the ignored-offset contractions. The Artin row uses mod512 matrices, not a smaller precision followed by unjustified division. The two frame cosets and four orientations modulo8 give eight configurations per place; the same exact leading-monomial calculation yields the singleton values

    (0,64,64,0) mod128,

whose sum is zero mod128. Sign changes in sqrt15 are matched between the norm pair and kappa4(540), as in A239; their contractions agree. This is a separate actual local sign and linear-system replay on the pinned A205 representative, not a derivation of that representative from necessary local equations.

Now apply A223/A43's exact global fine duality: Delta=delta_4(y_low) is killed by 2 and belongs to 4 A[8], with fine dual group C16+C8+C2². The 714 and 119 long factors generate modulo the short factors, and Delta annihilates the latter. The two exact zero pairings therefore give Delta=0. This independently corroborates A238–239, on their stated earlier arithmetic and geometric inputs. In particular the prescribed y_low=e3 kappa4(mu) has an integral preimage in H^1(G_Q,S,L), and compatible lifts to every F_n exist. We have not constructed the actual full integral cocycle or the required higher finite evaluations. Nor have we proved the exact two-zero scalar vanishes: b,d are even, and the exact ideal is still zero when b≠0 and 16d Z2 when b=0 in A211's conventions.

Publication refresh A44/A242 proves the actual normalized pure shadows of this prescribed lift and the sharper single-column stopping tests. We credit A. To obtain the next bits it now suffices to construct ONE actual prescribed lift at modulus256 and evaluate its original marked pairings: b/2 mod2 is w(Y_7)/16 mod2 at modulus128 (or the reduction of that lift), d/2 mod2 is Z'(Y_8)/16 mod2 at modulus256. The existence of these lifts is proved, but the next digit calculation and exact b,d are unresolved. Do not retry the already settled F7/F9 existence test as if it were the stable-basis evaluation.

## 5. Verification scope

Run node research/relative-addition-geometry/check_e27_marked_artin.js. Exact ECMAScript execution: 2048 actual mod16 root-map evaluations, their 2048 quartic checks and 10240 generator cocycle checks; 65536 candidate-selection matrix cases covering every mod32 lift in both cases; 48 selected 714 local configurations, 96 eighth-root action checks, all primitive/kernel and ignored-offset checks, and 32 separate 119 configurations. Both fine-pairing sums zero. The same source contains the elementary halving construction and all actual arrays; the primary arrays, earlier global cochain laws, duality and A43 leading Tate comparisons are pinned inputs, not assumed verified merely from these finite tests. This is an independently implemented arithmetic audit with alternative root functions and different sparse primitive, not a re-run of A43's Python scripts (local network DNS prevents retrieving them into the container). No assertion of independent verification of all prior arithmetic prerequisites or a general global Selmer solver. Request independent specialist review of the remaining geometric leading-phase arguments and original integral fine duality. No RAG-P1 or other central gate follows from this fixed-fiber result.

## Publication refresh

Main CP081/CB107 and C36/AP182–183 independently replay the same fine-class zero pairings, and CP082 accepts the prescribed boundary zero at that scoped interface. This E27 implementation was undertaken while A43 was being published and is an additional independent exact computation, not a second claimed resolution of d. The current A45/A243 result at ad742051d4e3005e7faf8f459f7cb9d446658b93 is b/2=0 mod2, hence b is divisible by 4, while d is even. A244 and C38/AP189 isolate the next order-four reference boundary for d/2. Do not retry the settled prescribed-class existence or claim the stable basis evaluated by this audit. No independent review of A243/A244's new arithmetic inputs has been performed here; use them at their stated scopes.
