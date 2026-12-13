# When Fourier height survives the surrounding layers

The [Fourier counter calculation](../142/Fourier.md) concerns a single matrix. In a product, a large matrix may be followed by its inverse. Here is a sufficient indexing condition under which the height contributions add, including through the ordinary expansion that returns the field tower to its previous scale. This concerns one implementation of [IR60 §§5–6](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L212-L332) and [S07-U](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/4d39ac0a589535681dd117daefca7a4d997e4a9c/research/all-degree-vojta/tower-transport.md#L78-L80).

Use projective **entry height**
$$
 h_E(A)=\sum_v n_v\log\max_{u,x}|A_{ux}|_v
$$
for nonzero matrices over a number field, with the usual normalized weights. It is nonnegative by the product formula for any nonzero entry, unchanged by a common scalar, permutations and repetitions, and bounded above by the positive-log row height.

## A fresh index

Let $A$ be the matrix so far, with old output index $u$. Repeat it on a new independent finite index $i$, so the initial action is $A\otimes I$. Apply a permutation $p_i$ of the old output at fixed $i$, then a matrix $T_v$ on the new index at the resulting old position $v$. Allow any final row permutation. Suppose
$$
 T_{p_i(u)}=T_u \quad\text{for all } i,u .
$$

Before the final permutation the matrix satisfies
$$
 B_{(p_i(u),j),(x,i)}=(T_u)_{ji} A_{ux}.
$$
Indeed the input fixes the new index and the old output before the permutation is uniquely determined. There is no sum over different paths. As $u,x,i,j$ vary this accounts for every entry once. Thus at each place
$$
 \|B\|_{\max,v}=\max_u\big(\max_x|A_{ux}|_v\big)\|T_u\|_{\max,v}.
$$

* For a common $T$ this gives **exactly** $h_E(B)=h_E(A)+h_E(T)$.
* For $T_u=cU_u$ with a common nonzero scalar and unipotent $U_u$, one has $h_E(B)\ge h_E(A)$. At infinity some diagonal entry has modulus at least one by the trace. At finite places the determinant gives the same lower bound on the largest entry. Sum and discard the scalar by the product formula.

## Applying the identity

Take a field change with the following explicit choices. Use a separate auxiliary index for each elementary operation, including each corner digit. Keep it as a repetition afterwards. Condition on each independently sampled destination or shift label throughout its word, and complete offset matchings **within** that fixed label. Use the same clearing scalar throughout each layer, including padding. Allocate repetition factors by products, as allowed by [IR60's size convention](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L407). For a fixed schedule a product of finitely many lengths polynomial in the interpolation parameter still has logarithmic size in that parameter.

1. For a Fourier digit the entire counter, node and jet index is fresh. The old-mask insertion depends on this index and the digit, and acts by a permutation on the old mask. Its removal is a final row permutation. In [IR60 §4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L187-L205) the polynomial defining the offsets depends on the digit, but the actual Fourier matrices and the cyclic counter decrement do not. Use the same block even for zero digits. The common-matrix case applies.
2. For the simple-root and box-filling steps, the word for the destination fixes the shift. The offsets update the old mask at that fixed destination, as in [IR60 (14)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L260-L291). Polynomial translation is triangular unipotent in a monomial basis, hence unipotent in Hermite coordinates. The factor in (14) is common. At the end the change of labels is a row permutation.
3. When reversing an ordinary expansion, first undo its endpoint permutation, supplying the missing repetition labels independently. This gives the old mask and the destination controlling the reversed word. Take a fresh node and jet index for each reversed move. Undo the removal permutation, translate by the negative shift and undo insertion. These permutations still preserve the control. This proves nondecrease through the return to the same scale at [IR60 line 324](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L324-L332).

For digit $b$ let $N_b=M_b\nu_b$ and let $C_b$ be the sum of the two Hermite basis heights in the previous calculation. The isolated counter transition is an $N_b$ by $N_b$ block. Passing from its maximum entry norm to its row norm costs at most $\log N_b$ globally, **without any counter cardinality factor**. Therefore for the indicated sequence of field changes
$$
 h_E(A_{\rm out})\ge h_E(A_{\rm in})+
 \sum_b\max\{0,\ 2(N_b-1)h(\theta_b)-C_b-\log N_b\}.
$$
Here $b$ runs over the multiplicative Fourier digits. A separate common additive corner block used for cyclotomic initialization has nonnegative entry height by the common-matrix case. With the [S07-U node choice](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/4d39ac0a589535681dd117daefca7a4d997e4a9c/research/all-degree-vojta/tower-transport.md#L37-L44), $M_b\asymp_s r_b/\alpha_b^2$ for fixed packet data and $\nu_b\asymp\alpha_b q$. For a totally real multiplier other than $0,\pm1$ and sufficiently large $M_b$, each such digit thus costs $\gg_s q r_b/\alpha_b$ with the same fixed data. This isolates the multiplier contribution. The [CP084-T generator bound](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/feabebe2a32923657e3bd864d8918e83ca1c8757/research/all-degree-vojta/CP084-short-relative-generators.md) concerns an upper bound on the available generator height.

The same argument applies to an appended reverse traversal **if** its auxiliary factors are freshly repeated as above. The reversed corner is, up to a scalar, the same construction with the inverse counter permutation, since $R^-R^+=R^+R^-=\theta^{N-1}I$. The proof then starts from any nonzero preceding matrix. It gives no such guarantee for a reversal reusing the original active indices. It also gives no lower bound on the minimum over all common refinements or on the geometric error.

## Two exact failures

Let $D=\operatorname{diag}(2,1/2)$. Its projective entry height is $\log 4$. Reusing its index for $D^{-1}$ gives height zero, while the independent tensor product has height $\log16$.

Even with a fresh index, take $A=D$, $p_0$ the identity and $p_1$ the transposition. Put $T_0=D^{-1}$ and $T_1=D$. Both have determinant one but the control changes. Each nonzero old entry now meets its reciprocal, leaving a permutation matrix. This explains why the fixed-control completion matters.

[Lean](../../formal/FreshIndex.lean) and [Natural Lean](../../natural/Reading/FreshIndex.lean) check the entry identity and the set of attainable products. [Exact examples](check.py) also test multiplicities and both failures. The height argument and applicability to the specified indexing await independent review.
