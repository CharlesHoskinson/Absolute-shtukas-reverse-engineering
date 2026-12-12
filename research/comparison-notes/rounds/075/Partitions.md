# Which groupings can match the cleared scalar value?

Local conditional deduction at M=25, with [Round 74](../074/Mark.md) comparison assumptions and the weight-two test field there. Fix the nonzero fivefold marked line of the depth-two projection. The supports now take **independent classes** on a finite family of one-generator products, with ordinary unweighted integration summed across products. Each product uses distinct positive parameters. The only allowed contact-one parameters are the two opposite values ±5u from the root channel, u a unit. All other contacts are at least two.

A prescribed nonzero element of that line is attainable exactly when at least one of the following occurs in the family.

* Some block contains exactly one contact-one parameter.
* Some block consists of the two contact-one parameters alone.
* Some block consists of a single contact-two parameter.

For the first case use the [free class](../072/Hit.md) with integrated trace ±5u. For the second use the [pair class](../073/Pair.md) with total −10u². For the last use the [contact-two witness](../068/Trace.md) with trace −5 times the residual unit. Each generates the indicated order-five line, so scale it and set all other inputs to zero. If no case occurs, a block with both signs also contains a higher contact and vanishes by [Sum](../074/Sum.md). A block with only higher contacts vanishes by that result for size at least two and by [Window](../067/Window.md) for a singleton of contact at least three. Thus every contribution vanishes, even for overlapping blocks.

For just the two native endpoints, only the last option remains. The contact-two parameters are precisely the two moving signs at index one on the depth-two endpoint. A partition obstructs the scalar value exactly when neither is a singleton. Grouping them with each other suffices. Grouping each with a different higher contact also suffices. Separating either one makes the scalar test pass. The result concerns arbitrary corrections after the indicated projection, without imposing the marked integer multipliers on the raw inputs.

## A comparison that cannot exist

On the common ordinary open complement the one-generator support for a product maps naturally to the support for the chart with the separate factors as generators. On roots, multiply the chosen roots of the individual factors to get a root of the product. The same multiplication applies to ratios in the nerve and commutes with transition powers and faces. Contravariance of cochains and taking the fiber from the ordinary unit give the asserted direction. Each individual factor also maps to the separate-generator support by forgetting the other roots, restricting ordinary complements to the common open. These statements use compatible local trivializations of the factor line bundles.

For the two native contact-two factors the reverse direction cannot preserve all ordinary images, even on degree-one Thom inputs. Otherwise compose the map from a single factor with this reverse map. The singleton witness has nonzero integrated trace while the product image is zero. This contradicts compatibility with forgetting support and integration. Equivalently the ordinary image of the separate-generator support strictly contains the product image on this test, assuming these natural nerve comparisons. This argument needs no Thom isomorphism for the separate-generator chart. It rules out replacing one chart by the other via a trace-preserving inverse.

Passing this test gives neither equality in ordinary supported cohomology nor the two marked homotopies. For a morphism retaining the proper source see [Cover](Cover.md).
