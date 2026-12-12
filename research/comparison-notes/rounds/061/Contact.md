# Contact one on a paired positive support

Local conditional deduction for the first question of [IR41](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/31134a40579252a4a70c6bebb61b771dc4203038/research/independent/43-marked-trace.md). Use its positive-support projection with j=1, i=2 and M=5^n. Assume the normalized ordinary monic pushforward of [IR40 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md) also for the quadratic map below, with generic trace equal to the sum on each fiber. Require equal scalar coefficients on the two signed blocks in the projected raw trace.

For the contact-one parameter a=5u the two signed factors together have ring

    C = O[Z]/(Z^(2M)−a²) = D[Z]/(Z²−W),   D = O[W]/(W^M−a²).

The basis 1,Z makes this finite free. A single degree-one class on C pushes to a class on D. The two generic roots over W have opposite signs and lie in different signed blocks since M is odd. Their sums over all W give exactly the total trace on C. The parameter a² has contact two, so IR40 kills this sum modulo five in the common testing field. Squaring the chosen compatible roots supplies the needed roots for D. Higher contacts vanish separately. Thus such paired corrections cannot change the depth-two top projection in IR41, even when the contact-one endpoint is present. For a larger product restrict to the pair first. Equal weights follow from Z ↦ −Z whenever that symmetry preserves the whole oriented integration and projection.

Separate classes on the two factors need not come from C. Their restrictions to O[Z]/(Z^M−a,2a) would have to agree. Even agreement alone has not been shown sufficient here. For the single factor the map from D reduces on residue rings to W ↦ Z² in k[Z]/Z^M, which misses Z. Its generic rank is one and it cannot be finite free of rank one. The paired proof therefore leaves unrestricted single-factor corrections open. It also gives no vanishing modulo 25 for the cleared columns.
