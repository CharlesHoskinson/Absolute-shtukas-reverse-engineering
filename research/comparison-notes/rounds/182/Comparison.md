# A two-row comparison over number fields by Taylor determinants

Local proof for independent review. The object is exactly [IR44 (2)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1d7774d6b55f09e513425d81ee9520fd460ae668/research/independent/46-number-fields.md). The generic-fiber input is the semistability argument of IR42 as detailed in [round 178](../178/Determinant.md). The estimate uses no arithmetic surface positivity theorem, conductor bound or height conjecture. It applies to arbitrary rational or number-field inputs, including those with no predecessor in [round 181](../181/Cubic.md).

## Statement

Use a number field K of degree D, z different from 0,1, H=h(z), d≥2, rational α,β>0, and rational labels θ_i separated on the circle by at least δ=(α+β)/d. Consequently α+β≤1. Take λ_i in K nonzero. Sum logs over all embeddings counting conjugates separately and all finite places with log absolute value −v_p times log Np, then divide by D.

At a finite place put e=max(0,v_p(1−z)). If e=0 use
$$
 m_p=\min_i(v_p(λ_i)-θ_i v_p(z)).
$$
If e>0 set a=v_p(λ₁)+αe, b=min_{i>1} v_p(λ_i−λ₁), and use m_p=min(a,b). Allow b=∞. Write
$$
 g_p=\min(β,|a-b|/e).
$$
At an embedding let J_σ=−log|1−z| when |1−z|≤1/2 and zero otherwise. Set v_i=λ_i z^{−θ_i} using the logarithm based at 1 on the close disk. With mean v_* use
$$
 P_σ^2=\sum_i|v_i-v_*|^2+d\exp(-2αJ_σ)|v_*|^2.
$$
Write J for the average of J_σ, A=J+Σ e log Np /D and
$$
 R=J+\frac1D\sum_{e>0} e(1-g_p/β)^2\log Np.
$$
We obtain
$$
 \boxed{\mathcal H=\frac{\sum_σ\log P_σ-\sum_p m_p\log Np}{D}
 \ge -\frac{α}{2β}\log d-\frac{α A}{d}-\frac{β R}{4}
       -3\frac{(α+β)^2}{β}.} \tag{1}
$$
For a bound uniform in the row replace |a−b| by dist(αe,ℤ), which can only increase R. In particular R≤A. The coefficient 1/4 comes from the variance in a two-dimensional symmetric power, independent of the ambient rank. Relative to IR44 (3) this lowers the linear βA term for d>2, at the expense of a larger bounded error for fixed parameters. We make no optimality claim.

## Matrix and local frames

Shift all labels by their negative mean. By the product formula for z this preserves the left side, and the close finite places have v_p(z)=0. Thus Σθ_i=0.

Use exactly the matrix of round 178 over K. Its columns T^n X^I have |I|=k and 0≤s=n+θ·I<kδ. At 1,z take symmetric powers of constant K-frames with first rows the ones row and λ, retaining divided Taylor orders l<γ I₁ for γ=α,β respectively. To apply the rank proof one may shift each θ_i by an integer to [0,1) and compensate by shifting n oppositely in each column. The local diagonal monomial changes are invertible near 1,z, with prescribed rows adjusted by their center values, still all nonzero. The jet justification follows below. Alternatively the Kummer characters in that proof depend only on the labels modulo one. Full column rank follows over one complex embedding and hence over K.

Let r be the number of indices I and M=Σ(I₁²−I₁I₂)=rk(k+d)/(d(d+1)). Limits take k to infinity with all other data fixed. We use the row determinant calculation, complementary minors and symmetric unit coordinates at infinity of round 178. The row excess is O(r). Each change has entries bounded by exp(O_input(k)), so complementary minors contribute o(M), also after composing finitely many changes. The product formula on any one nonzero maximal minor gives a nonnegative sum of log maximal norms. All but finitely many finite places allow integral frames with unit determinant and integral entries throughout.

At infinity allow a holomorphic frame B(T) with correct first row up to scalar at the center w. Relative to its constant value, the matrix is identity plus O(T−w). The symmetric entry from input first exponent j to output i vanishes to order at least max(0,i−j). Therefore at l<γi the required input orders t satisfy t≤l−max(0,i−j)<γj. For j≥i this follows directly from l<γi. This jet change is triangular by order with identity diagonal. Cauchy on a fixed smaller disk bounds its entries by exp(O_input(k)). In particular we may insert diag(T^{θ_i}) before constant unitary changes. The scalar in each column becomes T^s. This removes any cost proportional to the unshifted Laurent exponent.

At 1 use the unimodular ones frame of round 179 at finite places and a unitary frame with normalized ones row at infinity after the analytic diagonal change. At nonclose z use the usual diagonal scaling of round 178 at finite places and the analytic diagonal at infinity, followed by normalization of the prescribed row. At a close place subtract the retained Taylor polynomials at 1, component by component, from the series used at z. This is a shear using first rows. In first-frame coordinates stretch the first direction by absolute value |z−1|^{−α} before normalizing the second row. The complex diagonal uses one branch on the whole disk about 1. Thus the second dual norm is exactly P_σ, since in the first unitary frame the component parallel to the ones row is divided by the stretch. The finite dual norm has log −m_p log Np, allowing local fractional valuations. Centering the labels makes the diagonal determinant have absolute value one.

Hence reversing the row changes in the upper bound on the original minors contributes after normalization by M and averaging
$$
 α\log\sqrt d+β\mathcal H-αβ A+o(1).
$$
Indeed the log row determinant per M at weight γ is γ times minus the log dual norm plus γ times the log absolute scaling determinant, less γ times the log absolute original frame determinant. The latter terms cancel globally. Taylor subtraction has determinant one. We next bound the transformed minors.

## Close places and the two directions

At the first center rotate the complement of the first direction so the second functional only uses the first two coordinates. This is unitary at infinity and unimodular at finite places by choosing a minimum-valuation difference. At z the last d−2 directions can be left fixed. Fix their exponents, leaving degree m in the first two directions. Index output by first exponent i and input by j=0,…,m. At infinity use the unitary two-dimensional change in unit symmetric coordinates. At a finite place put the dominant input first as in [round 179](../179/Local.md), interchanging directions if necessary. Then the symmetric entry has valuation ≥eg_p|i−j| by the binomial formula applied to the triangular normalized block. Write h_j=j or m−j for the first exponent before interchange.

Put x=z−1 and a_j=ceil(αh_j). For output order l<βi expand the remainder on the Taylor rows at 1 of orders a_j+t, t≥0. Besides the symmetric entry the multiplier is
$$
 \text{stretch}^{h_j}\binom{a_j+t}{l}x^{a_j+t-l}.
$$
At a finite place its valuation is at least e(t−l). Taylor rows at 1 are integral by the Laurent binomial formula. At infinity the stretch cancels at most a_j powers of |x|. Both expansions converge. In a determinant, two choices of the same input (j,t) within one block give identical rows and vanish. This remains true in a rectangular matrix after any row deletions.

Set g=g_p at finite places and g=0 at infinity. Put w_j=gj+(β−g)m/2. For all assignments of distinct tails to the selected second rows,
$$
 \sum(t+g|i-j|)\ge\sum_{\text{selected}}w_i-
 \sum_{\text{blocks},j}\sum_{t≥0}(w_j-t)_+ .
$$
Indeed w_i−w_j≤g|i−j|. At most O(r) outputs are missing, each with w_i≤k. The last inner sum is w_j²/2+O(w_j+1). Summing l over available orders gives at most Σ β²i²/2+O(rk). Thus
$$
 \sum(l-t-g|i-j|)≤\tfrac12\sum_{\text{blocks},i}(βi-w_i)^2+O(rk)
 =\tfrac14(β-g)^2 M+O(rk). \tag{2}
$$
For the equality, i−m/2=(I₁−I₂)/2 and Σ(I₁−I₂)²=2M. This gives the finite part of β²R/4. At infinity we also need an absolutely summable estimate.

## Archimedean costs

Use radius 7/8 around 1 and (7/8)|z| at nonclose z. Cauchy on T^s costs (15/8)^{kδ}(8/7)^l per row, keeping the additional |z|^{s−l} at nonclose z. The first factor can be used once for every row including close second rows, where it comes from the tail row at 1. Its total log cost per M tends to (d+1)(α+β)² log(15/8)/d. The first orders cost α² log(8/7) in the limit.

At close z after removing (15/8)^{kδ} the absolute cost for each tail term is at most
$$
 (8/7)^{a_j+t}(3/2)^{a_j+t}2^l |x|^{t-l}
 =(12/7)^{a_j}(6/7)^t(2|x|)^{t-l}4^l .
$$
Here the binomial bound follows by taking the coefficient in (1+u)^{a_j+t} at radius 1/2. As 2|x|≤1, (2) charges at most β²J_σ/4 after division by M for the factors (2|x|)^{t−l}. Summing the residual geometric series and the choices of j costs O(rk log(k+2)) in the log for fixed d, as does expanding determinants. The factor 4^l costs β² log 4 per M, which also covers nonclose (8/7)^l. Finally a_j≤αm+1 and Σ m I₁=Σ(I₁²+I₁I₂)=3M+O(rk), so the remaining factor costs at most 3αβ log(12/7).

## Nonclose columns and summation

At every nonclose place retain |z|^{s−l} in second rows. The normalized signed sum of log|z| there is −Z, where Z is the mean over all embeddings of log|z| on the close set and zero elsewhere. Let Z_+, Z_- similarly average the positive and negative parts, both nonnegative. As in round 178, each term uses distinct columns for the βrk/d+O(r) second rows. Within each I the available s are spaced by one in [0,kδ). The sum of n chosen exponents is between n²/(2r)−O(n) and nkδ−n²/(2r)+O(n), by summing within I and applying Cauchy–Schwarz. Thus the total contribution per M is at most
$$
 \frac{d+1}{d}\left[β(α+β)(H-Z_+)-\frac{β²}{2}(2H-Z_+-Z_-)\right]+β²Z+o(1).
$$
The Z_- coefficient is nonpositive. The Z_+ coefficient is β²(d−1)/(2d)−αβ(d+1)/d, so it can be positive. Charge at most (β²/2) log(3/2), since close embeddings have |z|≤3/2. Subtracting the stretch cost αβ A leaves at most αβ A/d+((d+1)/d)αβ log 4+(β²/2) log(3/2) since |H−A|≤log 4.

Combining the bounds with the product formula yields (1). Explicitly the error before dividing by β is bounded by
$$
 \tfrac32(α+β)^2\log(15/8)+α²\log(8/7)+β²(\log 4+\tfrac12\log(3/2))+
 αβ\left[3\log(12/7)+\tfrac32\log 4\right]≤3(α+β)^2.
$$
The coefficients of α², αβ, β² on the left are respectively below 1.08, 5.59, 2.54. No convergence rate in k uniform over fields or parameters was used.

## Critical separation, including α=1

For arbitrary rational 0<α≤1, assume only separation α/d. Denote the left side by $\mathcal H_α$. Decrease the first weight by a rational 0<β<α. The finite minimum at depth e decreases by at most βe, and at a close embedding the norm increases by a factor at most exp(βJ_σ). All other terms are unchanged. Thus
$$
 0≤\mathcal H_{α-β}-\mathcal H_α≤β A.
$$
Apply (1) at weights α−β and β and use R≤A. Put $B=\tfrac12\log d+3α$, $C=5/4-1/d$. Then
$$
 \mathcal H_α+α A/d≥-αB/β-Cβ A.
$$
Taking the infimum of the cost over rational β and allowing the endpoint by a limit gives the uniform comparison
$$
 \boxed{\mathcal H_α≥-α A/d-2\sqrt{α B C A}-2B.}
$$
Indeed if the unconstrained minimizer is below α the cost is the square-root term. Otherwise the limit at α is at most 2B, also when A=0. This holds over all number fields with no discriminant term.

For sharpness take z=1−n with integer n≥3, all λ_i=1 and θ_i=(i−1)α/d. Here A=log n. Primes dividing n contribute α log n to the sum of minima and primes dividing n−1 contribute −(d−1)α log(n−1)/d. The real log norm is between 0 and (log d)/2. Hence
$$
 \mathcal H=-α A/d+O(1+\log d).
$$
Thus the coefficient cannot be decreased in this uniform problem. This example uses proportional prescribed covectors, which are permitted in IR44. It makes no claim for a problem excluding them. The endpoint argument by itself also works starting from IR44 (3). The separate new proof above supplies the comparison by the product formula and the continuous local cost.
