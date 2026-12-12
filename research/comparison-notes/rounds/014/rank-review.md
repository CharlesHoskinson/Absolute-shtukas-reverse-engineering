# Review of the leading defect rank

**Verdict.** [Rank.md](Rank.md) is correct under the pointwise hypotheses, including the freedom to choose every base-linear kernel correction. The two minima also hold on the **full exceptional module at this same leading layer**. Below I give an explicit polynomial correction for the larger target. This makes no assertion about higher powers of the uniformizer.

## Reduction and attainability

Use the notation of [point-review.md](point-review.md), with $h\ge h_{\rm tan}$, $0\le t<\min(v,h)$ and $v/M\le n$. The DVR has $r^M=p$ and $\nu$ is a unit times $r^{Mt}$. Write $\alpha=\bar a\ne0$ and $f=V^M-\alpha$ after reduction. For clarity $A=k[V]/(f)$ and $B=k[V]/(f^2)$ below are the residue spaces in Rank.md.

Before reduction the kernel of $T\to S$ is the exceptional coefficient module $E$ injected by multiplication by the original equation. The kernel for $T_1\to S$ is $S/(p^v)$ by the same injection. Both identifications come from cancellation in the ambient ring. In particular the map between kernel coordinates is reduction modulo the equation. The connections descend because the derivative of the equation is $p^h c_{\rm base}$ times itself, where $c_{\rm base}$ denotes the logarithmic parameter derivative in the pointwise review.

For a section written as monomial lift plus the equation times $Q$, factor out the equation in kernel coordinates first. The monomial commutator has the factor $\nu$ by (29.1). The variable derivative of $Q$ and the strict action on its inputs also have this factor. The coefficient derivatives have factor $p^h$, and the extra equation weight has factor $p^h c_{\rm base}=\nu M^2/b$. Both vanish after normalization modulo $r$ since $h>t$ and $2n-v/M>0$. Removing $\nu$ means taking the layer $r^{Mt}/r^{Mt+1}$ in the coefficient modules. This is unambiguous since $Mt<Mv$ and the modules are flat over the base modulo $p^v$ by their monic presentations. Directly reducing the original scaled operator modulo $r$ could lose the whole obstruction.

The induced maps on the kernel coordinates commute with projection from the full Laurent target to the strict residue $A$. In $B$ the map $A\to fB$ multiplying a representative by $f$ is injective even though multiplication on $B$ itself is not. The residue derivative on coefficients of each $W^j$ is $D_j=\ell V\partial_V-jV$. It commutes with multiplication by $f$ since $M=0$ in $k$. Any desired matrix from strict basis vectors to $fB$ in each output degree lifts by choosing polynomial representatives and lifting coefficients. Set all freely chosen coefficient derivatives to zero. Thus there is no extra integrality restriction on these residue sections.

## Rank bounds on the quotient

Put $m=M/p$. For $c\in\mathbf F_p$ and $P(X)=(X^p-\ell^{p-1}X)^m$ one has $P(D_c)=-c V^M$. On $V^i$ multiply the commuting factors $D_c-\ell(i+j)$ successively for $0\le j<p$. The successive outputs are $(-c)^j V^{i+j}$ after $j$ steps. The resulting $p$th step gives $-cV^p$, then take the $m$th power. This works also for $\ell=0$ and on Laurent monomials.

After inclusion and projection to a nonzero residue group, the commutator is the corresponding block of the full commutator, because the actions preserve each summand. Telescoping $P$ applied to that block yields $-cf$ times the projected section, of rank $mM$. Its image is contained in at most $M$ translates of the defect image. Hence the original rank is at least $m$. For degree-preserving maps apply the same argument separately to each nonzero degree modulo $p$ and sum, giving $M-m$. The monomial defect is precisely $-c$ times extraction of the coefficient of $V^{M-1}$, in kernel coordinates. This gives the degree-preserving minimum even in the full target.

For mixing on the quotient, the Sylvester operator between distinct residue groups has zero kernel by applying $P$ to the two actions. Their scalars differ by a nonzero multiple of $\alpha$, and finite dimensionality gives surjectivity. Thus one can repeat the same vector of $m$ summed scalars in all nonzero output groups as claimed. Surjectivity onto these $m$ scalars follows by using only group 1 inputs. The zero group is untouched.

## Extension to the full exceptional target at the normalized layer

The following avoids assuming that the off-diagonal Sylvester operator remains surjective on the infinite Laurent target. In kernel coordinates put $U=V^M$ and
$$
Q_*(U)=\frac1{p-1}\sum_{i=0}^{p-2}(U/\alpha)^i.
$$
This equals 1 at $\alpha$ and vanishes at every other point of $\alpha\mathbf F_p^\times$. Pair the $m$ copies in each group by the same ordering as in Rank.md. On one such copy write $e(y)=[V^{M-1}]y$ using the strict monomial representative. Prescribe the full defect block from nonzero group $c$ to nonzero group $d$ to be
$$
-c Q_*(U)e.
$$
Use zero for blocks involving group zero and for different copy indices. All nonzero output groups receive exactly the same $m$ polynomials, each a scalar times the fixed nonzero $Q_*$. This has rank $m$ and projects to the quotient construction.

The desired change from the monomial defect is $H(U)e$ with $H(U)=-cQ_*(U)+c\mathbf1_{c=d}$. It vanishes at $U=c\alpha/d$. Therefore $Y=(H(U)/(c\alpha-dU))e$ has polynomial output. On the space of maps from $A$ to the Laurent target let $L$ be left composition with $D_d$ and $R$ right composition with $D_c$. These commute. The polynomial identity above gives
$$
(P(L)-P(R))Y=(c\alpha-dU)Y=H(U)e.
$$
With $P^{[1]}(X,Y)=(P(X)-P(Y))/(X-Y)$ the polynomial divided difference, take the kernel correction $X_0=P^{[1]}(L,R)Y$. Then $(L-R)X_0=H(U)e$, exactly the required change. No operator inverse or infinite sum is involved. Lift these finitely many polynomial outputs coefficientwise to integral sections as above. The unit is preserved because the entire zero input group was left alone. Projection gives the matching lower bound. This realizes the two minima for the full leading defect, without imposing a multiplicative or neighborhood condition.

**Independent finite check.** A in-memory calculation constructed the polynomial quotient, telescoped the two powers in $P(X)=X^M-\ell X^m$, and checked $(L-R)X_0=H(U)e$ entrywise on the strict monomial basis. All 720 cases passed for $(p,M)=(3,3),(3,9),(5,5),(5,25),(7,7)$, both values of $\ell$ and all nonzero $\alpha,c,d\in\mathbf F_p$. The proof applies over arbitrary residue fields of the indicated characteristic.
