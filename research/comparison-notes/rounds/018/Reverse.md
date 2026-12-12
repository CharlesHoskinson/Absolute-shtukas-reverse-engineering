# Exact costs of one-sided reverses

The [cone computation](Result.md) gives sufficient conditions for reversing a map. The direction of the demanded identity matters. Fix the actual AP181 exterior comparison F from the total to the strict complex, at q≥1. Use the notation D=Mv, N=Mn, l=min(v,N), L=2N−l and E(i)=min(iD,D+L). Work integrally on the p-flat root chart. Costs below are least r-exponents of a scalar α acting by the indicated identity in the derived category. The reverse G goes from strict to total. All upper bounds can be realized by chain maps. We forget to the root base on this affine chart only.

| Requirement | A-linear | Base-linear |
|---|---|---|
| GF=α on total | E(q) | E(max(1,q−1)) |
| FG=α on strict | min(qD,L) | min((q−1)D,L) |
| Both for the same G | E(q) | E(max(1,q−1)) |

## Common construction and left lower bounds

Use the [triangular normalization](Cohomology.md). In the unpaired block of weight q the strict differential wedges by x=(r^L,f) and the total one by r^D x. The terms in form degrees h=0,1,2 are truncated at h=q. The comparison is r^((q−h)D) in degree h. A positive complementary weight adds the tensor factor [A → A] with differential r^l. The pure complementary block of first weight zero is compared identically.

For both identities at once, annihilating the cone suffices. To see this on chain maps use the free mapping cone with differential (dy+Fx,−dx). Its scalar homotopy has a lower left block G. The two diagonal identities give FG and GF homotopic to the scalar and the lower left equation gives the chain condition. Over A the cone is bounded free, so its derived annihilation gives such a homotopy. Over the base, the quotient homotopy of Result.md can be used on a projective replacement or the following explicit method. For exponent (q−1)D when q≥2, the diagonal reverse given by division of the scalar by the comparison works except at h=0 of the unpaired block. Let P be the base-linear map on degree one taking the second coordinate, subtracting its monomial representative modulo f and dividing by f. Thus P(xz)=z. Start with the rational diagonal reverse on this block and subtract the Hom differential of the homotopy from strict degree one to total degree zero given by r^(−D)P. In degree zero this cancels the only denominator, and in degree one the subtracted term is xP, integral. The composites remain homotopic integrally to the scalar because composing the homotopy with F on either side clears its denominator for q≥2. For smaller exponents from E(q−1) use the ambient bound D+L. At q=1 use the ambient construction.

For an ambient left identity restrict to f=0 and reduce modulo r^E(q). In the total unpaired degree zero the element 1 is a cycle since r^(D+L)=0. It has no incoming boundaries, and maps to zero since r^(qD)=0. This forces the full exponent. Here we use form degree, with shift −q understood. For a base left identity at q≥2 reduce over the base modulo r^E(q−1) and take the second basis vector in total form degree one. Its outgoing differential vanishes, its second coordinate modulo f detects its full order, and it maps to zero. At q=1 the class of x in the integral total cokernel has annihilator (r^D) and maps to zero. The reductions compute derived reduction since the ambient terms are base flat. These arguments also give the lower bounds for simultaneous identities.

## Right identities

For the ambient lower bound, represent the composite by chain maps and restrict to the unpaired summand. On strict degree zero it differs from the scalar by a multiple of the entries of x, and factors through multiplication by r^(qD). Thus α belongs to (r^(qD),r^L,f). Contraction to the base gives the stated bound. Diagonal division suffices at exponent qD. At exponent L and q≥2 the strict unpaired complex has the Koszul contraction by the first dual basis vector. On the other summands the complementary factor supplies a contraction for r^l, hence also for r^L. At q=1 the strict unpaired complex ends early. Subtract the Hom differential of r^(−D) times the first coordinate projection from the rational reverse with scalar r^L. This cancels the degree zero denominator and the correction in degree one is integral. After composing on the left with F the homotopy becomes integral, proving the right identity.

At q=1 a base right inverse is obtained by the same subtraction using P at scalar one. For q≥2, exponent (q−1)D follows from the simultaneous construction and exponent L from the ambient right identity. For the lower bound project to the unpaired top cohomology. The map there is

    A/(r^D(r^L,f)) → A/(r^L,f),   multiplication by r^((q−2)D).

A base-linear image of the strict class 1 must be killed by r^L. Reducing a representative modulo f then shows it is divisible by r^D in S=A/(f), by regularity of r there. Its image in S/(r^L) is divisible by r^((q−1)D). Faithful freeness gives the required bound.

At M=25, v=1, q=2 the ambient left and right costs in r units are 50 and 50 respectively since L=99. At v=5 they are 220 and 95. A right comparison alone can be substantially cheaper. None of these maps are required here to provide cup homotopies, a specific normalization on other grades, or a global sheaf map.
