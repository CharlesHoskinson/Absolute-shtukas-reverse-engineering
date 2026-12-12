# Period-to-Norm Trace and Circularity Audit of CB46 and CB100

---

## Main claim

### 0.1 Core Findings

1. **Both CB46 and CB100 trace cleanly and noncircularly back to the original complex Legendre periods and real Eisenstein–Kronecker series (AP24).** Neither CB46's full real-rank bound (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:7-11`), nor CB41/CB43's Euclidean quotient norm $\|\bar z\|_{\rm CB41}$ (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:137-153,173`; `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:148-157`), nor CB100's Deligne dual readout norm $\|\lambda\|_{\rm Deligne}$ (`brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:9,33-41`) uses $Q_\ell^0$, $M_\ell$, $I_k$, $R_*$, or any desired radical inequality.
2. **Direct period formula for the CB100 Deligne norm of the $f=1$ dual basis $\bar z^\vee$.** Combining AP24, CB9, CB36, CB40/CB46, CB41/CB43, and CB100 yields the exact, purely Archimedean identity (up to the fixed absolute Tate-trace scalar $1$ or $2$, `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:18,38`):
   $$
   \|\bar z^\vee\|_{\rm Deligne}
   =\|\eta_k\|_\infty\,\|\bar z^\vee\|_{\rm CB98,dual}
   =\frac{\|\eta_k\|_\infty}{\|\bar z\|_{\rm CB41}}
   =\frac{\|b(\eta_k\wedge\xi_a)-a(\eta_k\wedge\xi_b)\|_\infty}{\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty},
   $$
   and hence unconditionally from the periods (assuming the pinned AP24 polylogarithm realization and $a\le b$, $a+b=c>32$), for every even $k\ge4$,
   $$
   \log\|\bar z^\vee\|_{\rm Deligne}=h+O\bigl(k\log(2+k+Y)\bigr),\qquad h=\log c,\quad Y=K(1-a/c)/K(a/c)=O(1+h).
   $$
   The full height $+h=\log c$ arises purely from the cancellation $\log\|\kappa\|_\infty-\log\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty = \log a - (\log a - \log c) + O(k\log(2+k+Y))$, where $\kappa=b e_a - a e_b$ encodes the fixed integer relation $a+b=c$ (`brox/main/research/grh-comparison/22-marked-rank-two-arithmetic-quotient.md:15-18`).
3. **Sharp asymmetry between lower and upper bounds on $\|\bar z^\vee\|_{\rm Deligne}$.** The lower bound $\log\|\bar z^\vee\|_{\rm Deligne}\ge h-O(k\log(2+k+Y))$ follows in one line from AP24b's colliding-pair upper bound $\|\xi_a\|_\infty\le(a/c)\exp(O(k\log(2+k+Y)))$ alone (via $|\bar z^\vee(\xi_a\bmod P)|=a$); it does not even require CB46. By contrast, the matching upper bound $\log\|\bar z^\vee\|_{\rm Deligne}\le h+O(k\log(2+k+Y))$ requires CB46's full-rank lower bound on $\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty$ (without which $\|\bar z^\vee\|_{\rm Deligne}$ could blow up to $+\infty$, as occurs at weight $k=2$).
4. **Exact isolation of where $R_*$, $I_k$, and circularity enter.**
   - $R_*$ enters `CB41.4`, `CB43`, `CB98`, and `CB100` **solely** through the prescribed one-layer conductor scaling $M_\ell=\ell^{\mathbf1_{\ell\ \rm active}}Q_\ell^0$ (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:112`) and its dual $D_\ell=\ell^{-1}D_\ell^{\rm bdy}$ at active $\ell$ (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:108-114,122`).
   - $I_k=\prod_{\ell\ \rm active}\ell^{a_\ell+t_\ell}$ enters **solely** through the finite local/global cohomology lattices $Q_\ell^0=\ell^{a_\ell}\mathbb Z_\ell\bar z$ and $t_\ell=\operatorname{ord}_{L_\ell}(\operatorname{loc}_\ell(\bar z))$ (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:85-86,105-120`).
   - **Audit correction to `rounds/025/Hint.md:25`:** The proposed argument's statement that *"the CB43 quotient identity normalizes the real metric through that same lattice [$Q^0$]"* is inaccurate: the CB41/CB43/CB100 real norms never depend on $Q^0$. What **is** tautological (and circular if treated as a lower bound) is combining those period norms with the prescribed finite lattices $M_\ell$ or $M_\ell^\vee$ to obtain $\widehat{\deg}(M^\vee_{\rm Deligne})=\log R_*-h+O(E)$ (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:175-178`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:134`; `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:50`).

### 0.2 Notation Disambiguation Across Cited Files

Several letters change meaning across the cited files; we fix unambiguous symbols throughout:

| Symbol in source | Meaning in source | Exact `the source notes` `file:line` | Disambiguated symbol here |
|---|---|---|---|
| $s$ | $\min(a/c, 1-a/c) = a/c \le 1/2$ | `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:5` | $x = a/c$ (with $a\le b$) |
| $s$ | $\min(a,b)$ (integer) | `brox/main/research/grh-comparison/07-geometric-collision-line.md:5` | $a$ (with $a\le b$) |
| $s$ | $Y^2 \ge 1$ (squared period ratio) | `brox/main/research/grh-comparison/27-all-weight-real-rank.md:18` | $s = Y^2$ |
| $A$ | $\operatorname{area}(\Gamma)/\pi = Y/\pi$ | `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:11` | $A_{\rm area} = Y/\pi$ |
| $A$ | Parity sum over $(\text{even},\text{even})$ lattice points | `brox/main/research/grh-comparison/27-all-weight-real-rank.md:29` | $A_{\rm ee}$ |
| $A$ | Integer collision divisor ($A/a \in \{1,2\}$) | `brox/main/research/grh-comparison/07-geometric-collision-line.md:25` | $A_{\rm coll}$ |
| $M$ | Modified indexed rank-1 arithmetic line ($M_\ell=\ell^{\mathbf1_{\rm act}}Q_\ell^0$) | `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:112` | $M_{\rm line}$ |
| $M$ | Real two-mark mixed Hodge extension of $V$ by $\mathbb R(0)^2$ | `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:9` | $M_{\rm MHS}$ |
| $D$ | Raw $3\times3$ period determinant $\det(V,H,c_r V_0-2R_o-H_e)$ | `brox/main/research/grh-comparison/27-all-weight-real-rank.md:24` | $D_{\rm raw}$ |
| $D$ | Tate dual real MHS $\operatorname{Hom}(M_{\rm MHS},\mathbb R(1))$ | `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:9` | $D_{\rm MHS}$ |
| $D$ | Scaled compact-support boundary evaluation line in $Q^\vee$ | `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:108-114` | $D_{\rm bdy}$ |
| $D$ | Prime-minus-one exponent $\ell-1$ in growing-band family | `rounds/025/Family.md:14` | $D_{\rm fam}=\ell-1$ |
| $r$ | $k/2+1 \ge 3$ (weight exponent in CB40/CB42/CB46) | `brox/main/research/grh-comparison/27-all-weight-real-rank.md:7` | $r = k/2+1$ |
| $r$ | Number of even weights in a growing band | `rounds/025/Family.md:47` | $r_{\rm band}$ |

---

## 1. Trace Back to the Original Period Definitions

### 1.1 Legendre Curve, Rectangular Lattice, and Elliptic Integrals

Let $a+b=c>32$ be a primitive positive integer triple; relabel the two summands so $1\le a\le b<c$, and set $x=a/c\in(0,1/2]$, $h=\log c$, and $h_\infty=\log(c/a)=-\log x$ (`brox/d7b5a1c8/research/additive-period-geometry/02-architecture-and-higgs.md:27`; `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:5`; `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:5`; `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:7`; `brox/main/research/grh-comparison/27-all-weight-real-rank.md:7`). Note immediately that $1\le a<c$ implies the unconditional bound
$$
0 < h_\infty = \log(c/a) \le \log c = h,
$$
and $a\le b$ with $a+b=c$ implies $c/2\le b<c$, so $\log(b/c)\in[-\log 2,0]$ (`brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:113`).

The Legendre elliptic curve over $\mathbb Q$ is
$$
E_x:\ y^2 = z(z-1)(z-x),
$$
with nonzero $2$-torsion points ordered and channel-indexed as $T_1=(1,0)$ (channel $a$), $T_0=(0,0)$ (channel $b$), and $T_x=(x,0)$ (channel $c$) (`brox/d7b5a1c8/research/additive-period-geometry/02-architecture-and-higgs.md:30`; `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:5,15`).

Integrating the invariant differential $\omega=dz/y$ between consecutive real branch points $0<x<1<\infty$ via $z=x\sin^2 u$ and its reflected substitution yields a rectangular symplectic period basis whose real and imaginary periods are fixed multiples of the complete elliptic integrals $K(x)$ and $K(1-x)$, where
$$
K(t)=\int_0^{\pi/2}(1-t\sin^2\theta)^{-1/2}\,d\theta
$$
(`brox/d7b5a1c8/research/additive-period-geometry/07-full-regulator-and-stable-hodge.md:105`; `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:28`). Rescaling the complex uniformization to unit real period gives $E_x(\mathbb C)\cong\mathbb C/\Gamma$ with
$$
\Gamma = \mathbb Z + iY\mathbb Z,\qquad Y = \frac{K(1-x)}{K(x)}\ge 1,\qquad A_{\rm area} := \frac{\operatorname{area}(\Gamma)}{\pi} = \frac{Y}{\pi}
$$
(`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:11,28`; `brox/main/research/grh-comparison/05-full-support-real-metric.md:7,64`; `brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:29`). (For $x>1/2$, applying $x\mapsto 1-x$ interchanges $T_0,T_1$ by an affine root change and complex quadratic twist, which is an isometry on the polarized norm and leaves even weights invariant, `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:28`.)

**Cusp-height asymptotic (unconditional from elliptic integrals):** For $0<x\le 1/2$, $K(x)=\pi/2+O(x)$, while setting $\theta=\pi/2-t$ in $K(1-x)$ compares $x+(1-x)\sin^2 t$ with $x+t^2$ (error $O(xt^2+t^4)$, integrable reciprocal-root discrepancy $O(t^2/\sqrt{x+t^2})$), yielding $K(1-x)=\tfrac12\log(1/x)+O(1)=\tfrac12 h_\infty+O(1)$, and hence
$$
\pi Y = h_\infty + O(1),\qquad Y = \frac{h_\infty}{\pi}+O(1) = O(1+h)
$$
(`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:73`; `brox/main/research/grh-comparison/05-full-support-real-metric.md:93`; `rounds/024/Growing.md:41`). No arithmetic height or radical inequality is used here.

### 1.2 Half-Period Characters and the Real Eisenstein–Kronecker Regulator

Under $\Gamma=\mathbb Z+iY\mathbb Z$ with $0<x\le 1/2$, the isolated root $T_1=(1,0)$ (channel $a$) corresponds to the half-period $1/2\in\mathbb C/\Gamma$, and the two colliding roots $T_0=(0,0)$ (channel $b$) and $T_x=(x,0)$ (channel $c$) correspond to $iY/2$ and $(1+iY)/2$ in some order (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:28`; `brox/main/research/grh-comparison/05-full-support-real-metric.md:7`; `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:26`).

For $\gamma=m+inY\in\Gamma\setminus\{0\}$ and $A_{\rm area}=Y/\pi$, the unitary lattice character is $\langle\gamma,T\rangle=\exp((\gamma\bar T-T\bar\gamma)/A_{\rm area})$ (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:20`). Direct evaluation verifies the three characters used in CB9/CB36/CB40/CB46:
- $T=1/2$: $\gamma\bar T - T\bar\gamma = inY$, so $\langle\gamma,1/2\rangle = \exp(i\pi n)=(-1)^n =: \chi_I$.
- $T=iY/2$: $\gamma\bar T - T\bar\gamma = -imY$, so $\langle\gamma,iY/2\rangle = \exp(-i\pi m)=(-1)^m =: \chi_M$.
- $T=(1+iY)/2$: $\langle\gamma,(1+iY)/2\rangle = (-1)^{m+n} =: \chi_{MN}$.

These match `brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:29` and `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:26` exactly.

### 1.3 Polarized Hodge Norm and Pinned Polylogarithm Formula (AP24a)

Let $H=H_1(E(\mathbb C),\mathbb R)$ (covariant homology, pure weight $-1$, matching the covariant Tate module $H_\ell=T_\ell E\otimes\mathbb Q_\ell$ of `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:11`) and $V=\operatorname{Sym}^k H(1)$ (pure weight $-k-2$, Hodge types $(-i-1,-j-1)$ for $i+j=k$, all indices $\le -1$, so $F^0 V_{\mathbb C}=0$; `brox/main/research/grh-comparison/03-C05-audit-and-lattice-bridge.md:44`; `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:11`; `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:9,20`).

With $\omega=dz$, $\omega^*$ representing $d\bar z/A_{\rm area}$, and dual basis $u=\omega^\vee, v=(\omega^*)^\vee$ of $H_{\mathbb C}$, AP24a imposes the polarized Hodge norm $\|\omega\|^2=A_{\rm area}$ and unit Tate generator (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:11`). Hence $\|\omega^*\|^2=A_{\rm area}^{-1}$, $\|u\|^2=A_{\rm area}^{-1}$, and $\|v\|^2=A_{\rm area}$. Under the quotient Hilbert tensor norm on $\operatorname{Sym}^k H$ (identifying $u^i v^j$ with the symmetric average of $\binom{k}{i}$ orthogonal permutations in $H^{\otimes k}$), the monomials $u^i v^j$ ($i+j=k$) are mutually orthogonal with exact squared norms
$$
\|u^i v^j\|^2 = \frac{A_{\rm area}^{-i} A_{\rm area}^j}{\binom{k}{i}} = \frac{A_{\rm area}^{j-i}}{\binom{k}{i}}
$$
(`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:11`). This norm is invariant under complex uniformization rescaling $z\mapsto\lambda z$ ($\lambda\in\mathbb C^\times$).

**Pinned polylogarithm realization (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:9-22`; `brox/main/research/grh-comparison/05-full-support-real-metric.md:5`):** Using the Beilinson–Levin small elliptic polylogarithm in Bannai–Kobayashi–Tsuji (Ann. Sci. ENS 43, 2010, Def. 2.8, (A.27), Lemma A.28, Thm. A.29) contracted in Kings's convention (arXiv:1304.7161v2, §1.1, §§4.1–4.2, Def. 4.2.2, Prop. 4.4.1; nominal level $N=4$), the untwisted real representative of the weight-$k$ Eisenstein regulator (even $k\ge2$, $r=k/2+1$) is
$$
\mathcal R_k(T)=s_k P_k(T),\qquad
P_k(T)=\sum_{i+j=k}(-1)^j A_{\rm area}^{i+1} e^*_{-i-1,j+1}(T)\,u^i v^j,\qquad
e^*_{-i-1,j+1}(T)=\sum_{\gamma\in\Gamma\setminus\{0\}}\frac{\langle\gamma,T\rangle}{\bar\gamma^{\,i+1}\gamma^{j+1}}
$$
(`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:13-22`). All series converge absolutely since $k+2\ge4$. The scalar $s_k\neq0$ accounts for the nominal-level factor $-4^{k-1}$, the graded-normalized versus isogeny torsion splitting ($4^{k+1}$), and fixed symmetric-power/Tate conventions, satisfying $|\log|s_k||=O(k)$ (or $O(k\log(2+k))$ allowing factorial conventions), independently of $x,T,a,b,c$ (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:22`).

Combining the coefficient $A_{\rm area}^{i+1}$ with $\|u^i v^j\|=A_{\rm area}^{(j-i)/2}/\sqrt{\binom{k}{i}}$, every $(i,j)$-monomial ($i+j=k$) has exact norm contribution
$$
\frac{|s_k|\,A_{\rm area}^{(k+2)/2}}{\sqrt{\binom{k}{i}}}\,|e^*_{-i-1,j+1}(T)|
=\frac{|s_k|\,(Y/\pi)^r}{\sqrt{\binom{k}{i}}}\,|e^*_{-i-1,j+1}(T)|
$$
(`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:30-33`).

**Real-place involution and weight-2 rank barrier:** The real-place involution $F_{\rm dR}=F_\infty\otimes c$ on $H^1(\mathscr D(V))\cong iV_{\mathbb R}$ leaves invariant $i V_{\mathbb R}^-$, where $F_\infty$ has eigenvalues $+1,-1$ on $H_{\mathbb R}$, eigenvalues $(-1)^a$ on $\operatorname{Sym}^k H_{\mathbb R}$ ($0\le a\le k$), and reversed signs after the Tate twist $(1)$. Thus $\dim_{\mathbb R}(i V_{\mathbb R}^-)=k/2+1$ for even $k\ge2$ (`brox/main/research/grh-comparison/03-C05-audit-and-lattice-bridge.md:44-46`; `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:24`; `brox/main/research/grh-comparison/27-all-weight-real-rank.md:12`). At $k=2$ this dimension is $2<3$, so full real rank on a 3-dimensional class span is impossible at weight $2$.

### 1.4 AP19 Bernoulli Normalization Matrix and Exact Column Scalars

In AP19b, the local Tate Kummer valuation tests on the three torsion classes $E_{k,i}=\mathrm{Eis}_k(T_i)$ ($i\in\{a,b,c\}$) satisfy $\rho_{p,k}(E_{k,j})=d'_p(A_k)_{ij}$ with the purely weight-dependent invertible $3\times3$ matrix
$$
A_k = b_k\bigl((1-r_k)I_3 + r_k\mathbf1\mathbf1^t\bigr),\qquad
b_k = -\frac{4^k B_{k+2}}{2k!(k+2)},\qquad
r_k = 2^{-k-1}-1
$$
(`brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:27-35,47,61`). Notice the exact values of the two distinct eigenvalues of $A_k/b_k$:
$$
1+2r_k = 2^{-k}-1 \neq 0,\qquad 1-r_k = 2 - 2^{-k-1} \in [3/2,2),
$$
and by $|B_{k+2}|=2(k+2)!\zeta(k+2)/(2\pi)^{k+2}$,
$$
|b_k| = \frac{(k+1)\zeta(k+2)}{4\pi^2}\left(\frac{2}{\pi}\right)^k,\qquad |\log|b_k|| = O(k).
$$
The normalized rational classes are $g_{k,j}=\gamma_{k,j}=\sum_i E_{k,i}(A_k^{-1})_{ij}$ (`brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:49`; `brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:9`), and the three basis vectors of CB36/CB38/CB40/CB46 are
$$
\eta_k = g_{k,a}+g_{k,b}+g_{k,c},\qquad
\xi_a = g_{k,b}-g_{k,c},\qquad
\xi_b = g_{k,c}-g_{k,a}
$$
(`brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:9-14`; `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:13`).

Acting with $A_k^{-1}$ on the regulator images gives the **exact** column normalizations in terms of the lattice character sums:
1. **Column $\eta_k$:** $A_k^{-1}$ acts on $\mathbf1$ by $(b_k(1+2r_k))^{-1}$. The sum of the three nontrivial characters is $\chi_I+\chi_M+\chi_{MN}=4\cdot\mathbf1_{2\mid m,\,2\mid n}-1$, so summing over $\Gamma\setminus\{0\}$ and scaling the even sublattice $(2m',2n')$ by $2^{-2r}=2^{-k-2}$ multiplies the untwisted sum by $4\cdot 2^{-k-2}-1=2^{-k}-1$ (`brox/main/research/grh-comparison/05-full-support-real-metric.md:38`). Because $1+2r_k=2^{-k}-1$, these two factors cancel **identically**, leaving exact scalar $s_k/b_k$ times the untwisted series!
2. **Column $\xi_a$:** $A_k^{-1}$ acts on differences by $(b_k(1-r_k))^{-1}$ (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:42-45`). The colliding character difference is $\pm(\chi_M-\chi_{MN})=\pm(-1)^m(1-(-1)^n)=\pm 2(-1)^m\mathbf1_{n\ \rm odd}$ (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:51-54`; `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:26`), leaving exact scalar $\pm 2s_k/(b_k(1-r_k))$ times the odd-$n$ twisted series $H$.
3. **Column $\xi_b$:** $A_k^{-1}$ gives scalar $\pm s_k/(b_k(1-r_k))$ times either $v_I-v_M$ or $v_I-v_{MN}$ (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:26-30`).

All three column scalars are nonzero weight-only constants with $|\log(\text{scalar})|=O(k)$ (or $O(k\log(2+k))$ under AP24a's convention allowance), independent of $a,b,c,Y,R_*,I_k$.

### 1.5 Exact Two-Sided Bounds for $\|\eta_k\|_\infty$ and $\|\xi_a\|_\infty$ (AP24b)

**Uniform upper bound on every class (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:34-37`):** For all $Y\ge1$ and $r\ge2$, $|e^*_{-i-1,j+1}(T)|\le\sum_{(m,n)\neq(0,0)}(m^2+n^2)^{-2}=:S_2(1)<\infty$. Summing the $k+1$ orthogonal monomials yields $\log^+\|\mathcal R_k(g_{k,j})\|_\infty\ll k\log(2+k+Y)$.

**Two-sided bound on $\|\eta_k\|_\infty$ (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:30-37`; `brox/main/research/grh-comparison/05-full-support-real-metric.md:40-44,64`; `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:41`):** The central $(i,j)=(k/2,k/2)$ untwisted series is $S_r(Y)=\sum_{(m,n)\neq(0,0)}(m^2+n^2Y^2)^{-r}$. Retaining $(m,n)=(\pm1,0)$ gives $S_r(Y)>2\zeta(2r)>2$, while every coordinate satisfies $|e^*_{-i-1,j+1}(\text{untwisted})|\le S_r(Y)\le S_2(1)$. By orthogonality across the $k+1$ monomials, for **every** even $k\ge2$ and $Y\ge1$,
$$
\left|\frac{s_k}{b_k}\right|\frac{2}{\sqrt{\binom{k}{k/2}}}\left(\frac{Y}{\pi}\right)^r
\le \|\eta_k\|_\infty
\le \left|\frac{s_k}{b_k}\right|\sqrt{k+1}\,S_2(1)\left(\frac{Y}{\pi}\right)^r.
$$
In particular, at $k=4$ ($r=3$), $\|\eta_4\|_\infty\asymp Y^3$ with fixed positive constants (`brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:41`); at general even $k\ge4$,
$$
\log\|\eta_k\|_\infty = \left(\frac{k}{2}+1\right)\log Y + O\bigl(k\log(2+k)\bigr) = O\bigl(k\log(2+k+Y)\bigr).
$$

**Two-sided bound on the colliding difference $\xi_a$ (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:40-71`):**
- *Upper bound:* For each odd $n\neq0$ ($B=|n|Y\ge1$), Poisson summation in $m$ on $F_n(z)=((z-inY)^{i+1}(z+inY)^{j+1})^{-1}$ with twist $(-1)^m$ selects frequencies $\nu\in\mathbb Z+1/2$. Shifting the integration contour by $-i\operatorname{sgn}(\nu)(B-1/2)$ crosses no poles and gives $|\widehat F_n(\nu)|\le C^{k+2}\exp(-2\pi|\nu|(B-1/2))$, summing to $O(C^{k+2}e^{-\pi Y})$. Multiplying by $A_{\rm area}^r$ and the column scalar gives $\log\|\xi_a\|_\infty\le -\pi Y+O(k\log(2+k+Y))$ (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:51-60`).
- *Lower bound:* At the central coordinate $i=j=k/2$, the Fourier transform of $(t^2+B^2)^{-r}$ is
  $$
  \frac{\sqrt\pi}{\Gamma(r)}\int_0^\infty z^{r-3/2}e^{-B^2 z - \pi^2\nu^2/z}\,dz > 0.
  $$
  Every summand ($n$ odd, $\nu\in\mathbb Z+1/2$) is strictly positive. Retaining $n=1,\nu=1/2$ and integrating over $[z_0, z_0(1+Y^{-1/2})]$ with $z_0=\pi/(2Y)$ (where $(1+w)+(1+w)^{-1}-2=w^2/(1+w)\le Y^{-1}$ limits the exponent loss to $\pi/2$, and $z^{r-3/2}\ge z_0^{r-3/2}$ for $r\ge2$, interval length $z_0 Y^{-1/2}$) yields lower bound
  $$
  \frac{\sqrt\pi e^{-\pi/2}}{\Gamma(r)}\left(\frac{\pi}{2}\right)^{r-1/2} Y^{-r} e^{-\pi Y}.
  $$
  Multiplying by $A_{\rm area}^r=(Y/\pi)^r$ cancels $Y^{-r}$ exactly, giving
  $$
  \log\|\xi_a\|_\infty = -\pi Y + O\bigl(k\log(2+k+Y)\bigr) = -h_\infty + O\bigl(k\log(2+k+Y)\bigr)
  $$
  (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:47,62-73`).

---

## 2. Selected-Plane Exterior Norms (CB9 and CB36)

Set $e_i=\eta_k\wedge\xi_i$ for $i\in\{a,b,c\}$ (`brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:15`; `brox/main/research/grh-comparison/22-marked-rank-two-arithmetic-quotient.md:11-12`).

### 2.1 Colliding Plane $e_a=\eta_k\wedge\xi_a$ (CB9)

Restrict to the two orthogonal monomials $(k/2,k/2)$ (central) and $(k/2+1,k/2-1)$ (adjacent), whose real series are the character sums of $f(m,n)=(m^2+n^2Y^2)^{-r}$ and $g(m,n)=(m^2-n^2Y^2)/(m^2+n^2Y^2)^{r+1}$ (imaginary parts vanish by $(m,n)\mapsto(m,-n)$ reflection; adjacent-to-central symmetric-tensor scale ratio is $\sqrt{(k/2+1)/(k/2)}\ge1$, `brox/main/research/grh-comparison/05-full-support-real-metric.md:32-36`).
- For $\eta_k$: the two coordinates are $S_r(Y)\ge2$ and $A_r(Y)=\sum g(m,n)$. Strict convexity of $\log\vartheta(e^u)$ ($\vartheta(t)=\sum_{m\in\mathbb Z}e^{-\pi tm^2}$, proven via $\frac{d^2}{du^2}\log\vartheta(e^u)=(\pi t)^2\operatorname{Var}(m^2)-\pi t M\ge \pi t M[\pi t(1-M)-1]>0$ for $t\ge1$ using $M<1/2$, and $\vartheta(t)=t^{-1/2}\vartheta(1/t)$ for $t\le1$) implies $Y\mapsto \vartheta(t/Y)\vartheta(tY)$ is nondecreasing for $Y\ge1$; taking its Mellin transform gives $\frac{d}{dY}(Y^r S_r(Y))=rY^{r-1}A_r(Y)\ge0$, so $A_r(Y)/S_r(Y)\ge0$ (`brox/main/research/grh-comparison/05-full-support-real-metric.md:40-52`).
- For $\xi_a$: writing $g(m,n)=(m^2+B^2)^{-r}-2B^2(m^2+B^2)^{-r-1}$ with $B=|n|Y$ and integrating $z^{r-1/2}e^{-B^2 z-\pi^2\nu^2/z}$ by parts gives $B^2 I_{r+1}=(r-1/2)I_r+\pi^2\nu^2 I_{r-1}$ (`brox/main/research/grh-comparison/05-full-support-real-metric.md:54-60`). Thus for every half-integer $\nu$, the adjacent-to-central Fourier transform ratio is
  $$
  1 - \frac{2B^2 I_{r+1}}{r I_r} = -1 + \frac{1}{r} - \frac{2\pi^2\nu^2 I_{r-1}}{r I_r} \le -1 + \frac{1}{r} \le -\frac{1}{2}.
  $$
- Because the adjacent/central slopes of $\eta_k$ and $\xi_a$ are $\ge0$ and $\le -1/2$, their $2\times2$ minor has magnitude at least half the product of their central coordinates, yielding (together with Hadamard's upper bound $\|\eta_k\|_\infty\|\xi_a\|_\infty$)
  $$
  \log\|e_a\|_\infty = -h_\infty + O\bigl(k\log(2+k+Y)\bigr) = \log(a/c) + O\bigl(k\log(2+k+Y)\bigr)
  $$
  for all even $k\ge2$ (`brox/main/research/grh-comparison/05-full-support-real-metric.md:28,64`).

### 2.2 Alternative Planes $e_b=\eta_k\wedge\xi_b$ and $e_c=\eta_k\wedge\xi_c$ (CB36)

For even $k\ge4$ ($r=k/2+1\ge3$), set $V=(S_r(Y),A_r(Y))$, $\theta=A_r(Y)/S_r(Y)\in[0,1)$, $s_0=2\zeta(2r)$, $V_0=(s_0,s_0)$, $c_r=1-2^{1-2r}>0$, and decompose $v_I=V-2R_o$, $v_M=-c_r V_0+H_{\rm all}$, $v_{MN}=-c_r V_0+H_e-H_o$ (`brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:24-38`). For each $n\neq0$ ($B=|n|Y$), the row-wise determinant functional $Q_{\theta,r,B}(x)=(\theta-1)(x^2+B^2)^{-r}+2B^2(x^2+B^2)^{-r-1}$ has Fourier transform
$$
\widehat Q(\nu) = \frac{\sqrt\pi}{\Gamma(r)}\left[(\theta+1-1/r)I_r + \frac{2\pi^2\nu^2}{r}I_{r-1}\right] > 0
$$
and derivative $\widehat Q'(\nu) = -2\pi^2\nu\frac{\sqrt\pi}{\Gamma(r)}[(\theta+1-3/r)I_{r-1}+\frac{2\pi^2\nu^2}{r}I_{r-2}]\le 0$ for $\nu>0$, using $r\ge3$ (`brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:40-64`). By Poisson summation and pairing half-integers against integers, $0\le\sum_m(-1)^m Q(m)\le 2\sum_m Q(m)$ (`brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:66-74`), so for $D_2(V,U)=S_r U_2 - A_r U_1$ one gets $D_2(V,R_n)\le0$, $D_2(V,H_n)\le0$, and $D_2(V,H_n)\ge 2D_2(V,R_n)$, whence both alternative minors satisfy
$$
D_2(V,v_I-v_M),\ D_2(V,v_I-v_{MN}) \ge c_r D_2(V,V_0) = c_r s_0(S_r-A_r) \ge 4Y^{-2r}
$$
(`brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:76-88`). Multiplying by the Hodge scale factor $Y^{2r}\exp(O(k\log(2+k)))$ cancels $Y^{-2r}$, and matching Hadamard's upper bound gives, uniformly for $i\in\{a,b,c\}$ and all even $k\ge4$,
$$
\log\|e_i\|_\infty = \log(n_i/c) + O\bigl(k\log(2+k+Y)\bigr) \qquad (n_a=a,\ n_b=b,\ n_c=c)
$$
(`brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:17,90,111`).

---

## 3. Complete Trace and Verification of CB46 (All-Weight Real Regulator Rank)

### 3.1 Cosine-Coordinate Change and Raw Determinant $D_{\rm raw}$

For even $k\ge4$ ($r=k/2+1\ge3$), project orthogonally onto the three monomial coordinates $(k/2+\ell, k/2-\ell)$ for $\ell=0,1,2$ (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:20`; `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:17`; `brox/main/research/grh-comparison/27-all-weight-real-rank.md:18-27`). Writing $\gamma=m+inY=\rho e^{i\phi}$ with $\rho^2=m^2+n^2 s$ ($s=Y^2$) and $\sin^2\phi = n^2 s/\rho^2$:
$$
\operatorname{Re}\!\left(\frac{1}{\bar\gamma^{\,r+\ell}\gamma^{r-\ell}}\right) = \frac{\cos(2\ell\phi)}{\rho^{2r}}.
$$
With $F_j(m,n)=(n^2 s)^j/(m^2+n^2 s)^{r+j}$ ($j=0,1,2$, numerator $1$ at $j=0$, $(0,0)$ omitted, `brox/main/research/grh-comparison/27-all-weight-real-rank.md:18-22`), the identities $\cos(0)=1$, $\cos(2\phi)=1-2\sin^2\phi$, and $\cos(4\phi)=1-8\sin^2\phi+8\sin^4\phi$ give the fixed invertible lower-triangular matrix
$$
M_{\cos}=\begin{pmatrix}1&0&0\\1&-2&0\\1&-8&8\end{pmatrix},\qquad \det(M_{\cos})=-16
$$
(`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:24`; `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:22`; `brox/main/research/grh-comparison/27-all-weight-real-rank.md:27`).

Let $V_0=(s_0,0,0)$ ($s_0=2\zeta(2r)$), $R_o,R_e$ be the untwisted sums of $(F_0,F_1,F_2)$ over odd and nonzero even $n$, $H=H_o, H_e$ their $(-1)^m$-twists, $R=R_o+R_e$, $V=V_0+R$, and $c_r=1-2^{1-2r}$ (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:22`). Using the character decompositions of §1.4 and subtracting column $1$ ($V$) and $\pm$ column $2$ ($H$) from column $3$ ($v_I-v_M=V-2R_o+c_r V_0-H_e-H_o$ or $v_I-v_{MN}=V-2R_o+c_r V_0-H_e+H_o$), the raw determinant is
$$
D_{\rm raw} := \det(V,\ H,\ c_r V_0 - 2R_o - H_e),\qquad E := H_2 R_{o,1} - H_1 R_{o,2}
$$
(`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:26-34`; `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:24-30`; `brox/main/research/grh-comparison/27-all-weight-real-rank.md:24-26`).

Multiplying by the three AP24 row scales ($s_k(Y/\pi)^r/\sqrt{\binom{k}{k/2+\ell}}$, §1.3), $\det(M_{\cos})=-16$, and the three column scalars ($b_k^{-1}$, $2b_k^{-1}(1-r_k)^{-1}$, $b_k^{-1}(1-r_k)^{-1}$, §1.4), the 3-coordinate Hodge minor equals
$$
\frac{32\,|s_k|^3\,\pi^{-3r}}{|b_k|^3 (1-r_k)^2\sqrt{\binom{k}{k/2}\binom{k}{k/2+1}\binom{k}{k/2+2}}}\,Y^{3r}\,|D_{\rm raw}|
=\exp\bigl(O(k\log(2+k))\bigr)\,Y^{3r}\,|D_{\rm raw}|,
$$
verifying `brox/main/research/grh-comparison/27-all-weight-real-rank.md:27` in both directions. Since orthogonal projection onto the three monomials does not increase triple wedge norms (and at $k=4$, where $\dim V_{\rm inv}=3$, accounts for all of $V_{\rm inv}$ up to the exact factor $\sqrt{2}\cdot\sqrt{2}=2$ from pairing $(3,1)$ with $(1,3)$ and $(4,0)$ with $(0,4)$), we have $\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty\ge\exp(-O(k\log(2+k)))Y^{3r}|D_{\rm raw}|$.

### 3.2 Exact Parity Identity (46.1) and Expansion Bound (46.2)

**Verification of (46.1) (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:29-33`):** Let $A_{\rm ee}, B, C, D'$ denote the positive lattice sums of $(F_0,F_1,F_2)$ over $(m,n)\neq(0,0)$ with parities $(\text{even},\text{even})$, $(\text{even},\text{odd})$, $(\text{odd},\text{even})$, $(\text{odd},\text{odd})$ respectively. Then:
- $V = A_{\rm ee}+B+C+D'$ and $A_{\rm ee}=2^{-2r}V$ (homogeneity of degree $-2r$), hence $V=(1-2^{-2r})^{-1}(B+C+D')$.
- Separating $n=0$ gives $A_{{\rm ee},n=0}=2^{-2r}V_0$ and $C_{n=0}=(1-2^{-2r})V_0$, so
  $$
  H_e = (A_{\rm ee}-A_{{\rm ee},n=0}) - (C-C_{n=0}) = A_{\rm ee} - C + (1-2^{1-2r})V_0 = A_{\rm ee} - C + c_r V_0.
  $$
- Therefore the third column of $D_{\rm raw}$ is $c_r V_0 - 2(B+D') - (A_{\rm ee}-C+c_r V_0) = -2B-2D'-A_{\rm ee}+C$. Adding $(2-2^{-2r})V = 2(B+C+D')+A_{\rm ee}$ (a multiple of column $1$) replaces column $3$ by $3C$.
- Subtracting $C$ from column $1$ gives
  $$
  D_{\rm raw} = \frac{3}{1-2^{-2r}}\det(B+D',\,B-D',\,C) = \frac{6}{1-2^{-2r}}\det(D',\,B,\,C) = \frac{6}{1-2^{-2r}}\det(C,\,D',\,B),
  $$
  using that $(D',B,C)\mapsto(C,D',B)$ is an even cyclic permutation. Identity (46.1) is exact, including its sign.

**Verification of (46.2) (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:35-46`):** Expanding $D_{\rm raw}=\det(V_0+R,H,c_r V_0-2R_o-H_e)$ via $\det(V_0,H,c_r V_0)=0$ yields exactly
$$
D_{\rm raw} = s_0(2+c_r)E + s_0\bigl\{H_2 H_{e,1} - H_1 H_{e,2} + c_r(H_2 R_{e,1} - H_1 R_{e,2})\bigr\} - \det(R,H,2R_o+H_e).
$$
With $H_*=\max_j|H_j|$, $0\le R_{*,2}\le R_{*,1}\le R_{*,0}$, $|H_{e,j}|\le R_{e,j}\le R_{e,0}$, $s_0=2\zeta(2r)\le 4$, and $c_r<1$: the $s_0\{\cdots\}$ bracket is bounded in absolute value by $4(2+2)H_* R_{e,0}=16 H_* R_{e,0}$; in $\det(R,H,2R_o+H_e)=\det(R_e,H,2R_o)+\det(R,H,H_e)$ (the repeated $R_o$ term vanishes), each $3\times3$ determinant has $6$ terms, bounding the magnitude by $6(2R_{o,0}+R_0)H_* R_{e,0}\le 18 R_0 H_* R_{e,0}$. Summing yields (46.2):
$$
|D_{\rm raw}-s_0(2+c_r)E| \le (16+18 R_0) H_* R_{e,0}.
$$
Also $R_0\le 20 Y^{1-2r}$ holds for all $r\ge3,Y\ge1$ by integral comparison (`brox/main/research/grh-comparison/24-growing-weight-real-rank.md:43,47`; `brox/main/research/grh-comparison/27-all-weight-real-rank.md:46`).

### 3.3 Exhaustive Partition of $(r,s)$ for All $r\ge3$, $s=Y^2\ge1$

The four regimes below cover every pair $(r,s)\in\mathbb Z_{\ge3}\times[1,\infty)$ with no gaps:

1. **Regime A: $r=3$ ($k=4$), $Y\ge1$ (CB40, cited at `brox/main/research/grh-comparison/27-all-weight-real-rank.md:138`).**
   - *$Y\ge2$ (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:37-83`):* Exact Fourier transforms of $B^{2j}(x^2+B^2)^{-3-j}$ are $\pi e^{-z}P_{2+j}(z)/(2^{2+j}(2+j)!B^5)$ with $z=2\pi B|\nu|\ge 2\pi>6$ at half-integer $\nu$. Since $P_3-6P_2=z^3-3z-3>0$ and $P_4-10P_3=z^4-15z^2-45z-45>0$ for $z\ge6$, we get $H_2\ge\tfrac54 H_1$ and $H_1\ge H_0>0$. Elementary integral bounds give $R_0\le 4Y^{-5}$ (checked: $3.693\le4$), $R_{e,0}\le \tfrac{1}{10}Y^{-5}$ (checked: $0.0982\le0.1$), and the $\nu=0$ term of $n=\pm1$ gives $R_{o,1}\ge\tfrac{5\pi}{8}Y^{-5}>\tfrac{15}{8}Y^{-5}$. Since $H_{e,1}\ge0$ and $c_0(H_2 R_1-H_1 R_2)\ge0$, the expansion yields $D_{\rm raw}\ge\bigl(\tfrac{13}{20}s_0 - \tfrac{36}{5}Y^{-5}\bigr)H_2 Y^{-5}\ge\tfrac{43}{40}H_2 Y^{-5}\ge H_2 Y^{-5}>0$, and retaining $n=1,\nu=1/2$ gives $D_{\rm raw}\gg Y^{-10}e^{-\pi Y}$, hence $Y^9 D_{\rm raw}\gg Y^{-1}e^{-\pi Y}$.
   - *$1\le Y\le2$ (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:84-104`):* Exact outward-rounded $2^{-64}$ integer interval certificate in `brox/main/research/grh-comparison/check_real_quotient.py` ($L=40$, square-shell tail $8\int_L^\infty u^{-5}du=2L^{-4}$, $s_0$ tail $2/(5L^5)$). Independently replayed during this audit: SHA-256 `a1fb2a62122761a4db50c8003d7a0325defa910cb416850cccabc7a5991808f2` matches `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:102`; output `evaluated=417, certified=209, depth_7=93, depth_8=39, depth_9=47, depth_10=30`, minimum lower bound $12890024199453980/2^{64}>0$.

2. **Regime B: $r\ge16$, $1\le s\le r$ (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:48-86`).**
   - Using $(1+x^2)^r\ge 1+rx^2$, $I_r:=\int_{\mathbb R}(1+x^2)^{-r}dx\le\pi/\sqrt r$. With $Y=\sqrt s\le\sqrt r$, $\zeta(2r),\zeta(2r-1)<11/10$, and $\pi<22/7$, integral comparison gives (46.3): $R_0\le 10 Y^{-2r}$ (checked: $319/35\approx9.114\le10$), $R_{e,0}\le 17\cdot 4^{-r}Y^{-2r}$ (checked: $561/35\approx16.029\le17$), and $T_{\ge3,0}\le 20\cdot 3^{1-2r}Y^{-2r}$ (checked: $2(1+22/7)(1+3/30)=319/35\le20$).
   - Dividing the $n=\pm1$ rows by $2Y^{-2r}$ yields $U_j=\sum_m(1+m^2/s)^{-r-j}$, $V_j=\sum_m(-1)^m(1+m^2/s)^{-r-j}$, and $U_M,V_M$ with extra factor $m^2$ at exponent $-r-2$. Since $U_1-U_2=s^{-1}U_M$ and $V_1-V_2=s^{-1}V_M$, exact algebra gives $V_2 U_1-V_1 U_2=s^{-1}(V_1 U_M-U_1 V_M)$ (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:64`).
   - By alternating series monotonicity and $(1+1/s)^{r+1}\ge(1+1/r)^{r+1}>e$, $V_1\ge 1-2(1+1/s)^{-r-1}>1-2/e>1/4$. For $x\ge1$, $\frac{d}{dx}[x^2(1+x^2/s)^{-r-2}]=\frac{2x}{s}(1+x^2/s)^{-r-3}(s-(r+1)x^2)<0$ (since $s\le r<r+1$), so $V_M<0$. With $U_M\ge 2(1+1/s)^{-r-2}$, multiplying by $(2Y^{-2r})^2=4Y^{-4r}$ gives $E_1\ge 2Y^{-4r}s^{-1}(1+1/s)^{-r-2}$ (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:72`).
   - Adding $|n|\ge3$ odd rows changes $E$ by at most $4R_0 T_{\ge3,0}$. Since $\frac{d}{ds}\log[s(1+1/s)^{r+2}]=(s-r-1)/(s(s+1))<0$ on $[1,r]$, the maximum of $s(1+1/s)^{r+2}$ is $2^{r+2}$. Thus $|E-E_1|/E_1\le 4800(2/9)^r<1.7\times10^{-7}<1/2$ for $r\ge16$, giving $E\ge Y^{-4r}s^{-1}(1+1/s)^{-r-2}>0$ (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:75-78`).
   - In (46.2), with $16+18R_0\le 196$ and $H_*\le R_0$, the error divided by $E$ is at most $196\cdot10\cdot17\cdot4\cdot2^{-r}=133280\cdot2^{-r}\le 2.034<4$ for $r\ge16$. Since $s_0(2+c_r)>2(2+1-2^{-31})>5$, $D_{\rm raw}\ge E$. Multiplying by $Y^{3r}$ and using $1\le Y\le\sqrt r$ gives $Y^{3r}D_{\rm raw}\ge\exp(-O(r\log(2+r)))$, which dominates $\exp(-\pi Y-O(r\log(2+r+Y)))$ (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:79-86`).

3. **Regime C: $r\ge4$, $s\ge r$ (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:88-121`).**
   - With $B_0=|n|Y$, $z=2\pi B_0|\nu|$, and $J_u(z)=\int_0^\infty x^{u-3/2}\exp(-x-z^2/(4x))dx>0$, the Fourier transform of component $j$ is $B_0^{1-2r}\sqrt\pi J_{r+j}(z)/\Gamma(r+j)$ (verified by setting $x=B_0^2 t$ in AP24b's Gamma-Gaussian integral). Integration by parts of $x^{u-1/2}e^{-x-z^2/(4x)}$ gives $J_{u+1}=(u-1/2)J_u+(z^2/4)J_{u-1}$, and $J_{u-1}>(u-5/2)J_{u-2}$ yields $J_u/J_{u-1}\le u-\tfrac32+z^2/(4(u-\tfrac52))$.
   - At half-integer $\nu$ with $s\ge r$, $z\ge\pi\sqrt r$, so $z^2\ge\pi^2 r>9r$. For $u\in\{r,r+1\}$ and $r\ge4$, $z^2(1-1/(u-\tfrac52))\ge 4(u-\tfrac32)$ (verified directly at $r=4$: $12\ge10$, $108/5\ge14$; for $r\ge5$: $9r(1-1/(r-5/2))\ge 27r/5>4r-2$). Substituting into the recurrence gives $J_{u+1}/(u J_u)\ge 1+1/(2u)$, hence by Poisson summation $H_2\ge(1+\frac{1}{2(r+1)})H_1$ and $H_1\ge H_0>0$. Therefore $H_*=H_2$ and $E=H_2 R_{o,1}-H_1 R_{o,2}\ge(H_2-H_1)R_{o,1}\ge H_2 R_{o,1}/(2r+3)$ (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:101-108`).
   - The $\nu=0$ frequency of $n=\pm1$ gives $R_{o,1}\ge 2 I_{r+1} Y^{1-2r}$. Using $I_r/I_{r+1}=r/(r-1/2)\le 8/7$ and $I_{r+1}\ge\int_{-1/\sqrt r}^{1/\sqrt r}(1+x^2)^{-r-1}dx\ge\frac{2}{\sqrt r}(1+1/r)^{-r-1}>\frac{1}{2\sqrt r}$ (since $(5/4)^5=3125/1024<4$), integral comparison for even $n\neq0$ gives $R_{e,0}/R_{o,1}\le 2^{1-2r}(\frac{\zeta(2r)}{2Y I_{r+1}}+\frac{I_r}{I_{r+1}}\zeta(2r-1))<\frac52 2^{1-2r}$ (checked at $r=4$: $\zeta(8)+\frac87\zeta(7)\approx2.156<2.5$, `brox/main/research/grh-comparison/27-all-weight-real-rank.md:110-116`).
   - In the expansion of $D_{\rm raw}$, $c_r(H_2 R_{e,1}-H_1 R_{e,2})\ge0$ (since $H_2\ge H_1>0$ and $R_{e,1}\ge R_{e,2}\ge0$) and $H_2 H_{e,1}-H_1 H_{e,2}\ge -H_2 R_{e,0}$ (since $H_{e,1}\ge0$ by positive Fourier transforms and $H_{e,2}\le R_{e,0}$). With $s_0\le4$ and $R_0\le 20 Y^{1-2r}\le 20\cdot 2^{-7}=5/32$, the possibly negative error divided by $E$ is at most $(4+18\cdot 5/32)(2r+3)(5/2)2^{1-2r}$, maximized at $r=4$ where it equals $5995/4096\approx 1.464<4$ (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:117-120`). Since $s_0(2+c_r)>5$, $D_{\rm raw}\ge E$.
   - Combining $E\ge H_2 R_{o,1}/(2r+3)\ge H_0\cdot\frac{Y^{1-2r}}{(2r+3)\sqrt r}$ with the AP24b saddle bound $H_0\ge Y^{-r}\exp(-\pi Y-O(r\log(2+r)))$ (§1.5; `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:140`; `brox/main/research/grh-comparison/27-all-weight-real-rank.md:121`) and multiplying by $Y^{3r}$ gives $Y^{3r}D_{\rm raw}\ge\frac{Y}{(2r+3)\sqrt r}\exp(-\pi Y-O(r\log(2+r)))\ge\exp(-\pi Y-O(r\log(2+r)))$.

4. **Regime D: $4\le r\le 15$, $1\le s\le r$ (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:123-138`).**
   - Uses exact identity (46.1) with positive column scalings $\lambda(s)=1, 1+s, s$ on $C, D', B$ respectively, so every summand is $(\lambda(s)/(m^2+n^2 s))^r (n^2 s/(m^2+n^2 s))^j\ge0$. Because $\lambda(s)/(m^2+n^2 s)$ is fractional linear (monotone on any subinterval $[a/b,c/b]\subset[1,r]$) and $n^2 s/(m^2+n^2 s)$ is nondecreasing, endpoint products enclose every summand rigorously. Truncating at $L=24$, every omitted lattice shell $h=\max(|m|,|n|)\ge L+1$ has $8h$ points bounded by $h^{-2r}$, giving unscaled tail $\le 8\int_L^\infty u^{1-2r}du=8L^{2-2r}/(2r-2)$, scaled by $\lambda(r)^r$ on the upper bound only (terms are nonnegative).
   - Independently replayed `brox/main/research/grh-comparison/check_real_rank_all.py` during this audit: SHA-256 `45c156fdd23e6800c00a0a4c9dbae4d4685cd70fd85d4eaa964bc993ae0224ff` matches `brox/main/research/grh-comparison/27-all-weight-real-rank.md:138`; output `evaluated 102 cover 57 minimum 1222868278906584966 scale 18446744073709551616` (per-$r$ counts match `brox/main/research/grh-comparison/27-all-weight-real-rank.md:135-136` verbatim). Because $4\le r\le15$ and $1\le s\le15$ form a fixed compact set, the positive uniform minimum is absorbed into the absolute $O(k\log(2+k+Y))$ constant.

Combining Regimes A–D with the Hadamard upper bound $\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty\le\|\eta_k\|_\infty\|\xi_a\|_\infty\|\xi_b\|_\infty\le\exp(-\pi Y+O(k\log(2+k+Y)))$ (`brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:36,47`) and $\pi Y=h_\infty+O(1)$ proves CB46's theorem (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:7-11`):
$$
\log\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty = -h_\infty + O\bigl(k\log(2+k+Y)\bigr) \qquad (\text{all even } k\ge4,\ \text{absolute implied constant}).
$$
*(Note on the three-active-channel hypothesis in `brox/main/research/grh-comparison/27-all-weight-real-rank.md:3`: the real-analytic estimate itself holds for every $Y\ge1$ and even $k\ge4$; all three channels being active is needed only to identify the 3-dimensional real span with the 3-dimensional $\ell$-adic indexed class space $U_k$ of AP19/CB38/CB41, `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:49`.)*

---

## 4. Trace of the Quotient Metric and Quotient Identity (CB38, CB41, CB43)

Set $B=\eta_k\wedge U_k\subset\bigwedge^2 U_k$, spanned by $e_a=\eta_k\wedge\xi_a$, $e_b=\eta_k\wedge\xi_b$, $e_c=\eta_k\wedge\xi_c$ ($e_a+e_b+e_c=0$). Define the fixed rational linear form $f:B\to\mathbb Q$ by
$$
f(e_a)=a,\qquad f(e_b)=b,\qquad f(e_c)=-c,
$$
with kernel $K=\mathbb Q\kappa$, $\kappa:=b e_a - a e_b = \eta_k\wedge x_K$ ($x_K:=b\xi_a-a\xi_b$), quotient line $Q=B/K\cong U_k/P$ ($P:=\mathbb Q\eta_k+\mathbb Q x_K$), and rational $f=1$ basis vector $\bar z\in Q$ satisfying $\bar e_i=f(e_i)\bar z$ (`brox/main/research/grh-comparison/22-marked-rank-two-arithmetic-quotient.md:9-18`; `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:118`; `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:24-26`).

Endow $U_{k,\mathbb R}$ with the positive definite AP24 real regulator norm (injective for every even $k\ge4$ by CB46), $B_{\mathbb R}=\eta_k\wedge U_{k,\mathbb R}$ with the induced exterior norm, and $Q_{\mathbb R}=B_{\mathbb R}/K_{\mathbb R}$ with the Euclidean quotient norm $\|\bar v\|_{\rm CB41}:=\operatorname{dist}_{B_{\mathbb R}}(v,K_{\mathbb R})$ (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:114`; `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:148`; `brox/main/research/grh-comparison/27-all-weight-real-rank.md:14`).

**Exact Euclidean chain (every step purely Archimedean, zero finite lattices):**
1. *Wedge volume identity (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:139`):* Writing $\xi_i=\alpha_i\eta_k+\xi_i^\perp$ ($\xi_i^\perp\perp\eta_k$) and $u_1=\eta_k/\|\eta_k\|_\infty$, the map $w\mapsto u_1\wedge w$ is an isometry $\eta_k^\perp\xrightarrow{\sim}B_{\mathbb R}$ with $e_i=\|\eta_k\|_\infty(u_1\wedge\xi_i^\perp)$. Hence
   $$
   v_B := \|e_a\wedge e_b\|_{\wedge^2 B,\infty}
   = \|\eta_k\|_\infty^2\|\xi_a^\perp\wedge\xi_b^\perp\|_{\wedge^2(\eta_k^\perp)}
   = \|\eta_k\|_\infty\,\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty.
   $$
   By §1.5 ($\log\|\eta_k\|_\infty=O(k\log(2+k+Y))$) and §3 (CB46), $\log v_B = -h_\infty + O(k\log(2+k+Y))$ (`brox/main/research/grh-comparison/24-growing-weight-real-rank.md:150`).
2. *Upper bound on the marked kernel generator $\kappa$ (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:143`; `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:151`):* By the triangle inequality, CB9 (§2.1), CB36 (§2.2), and $b<c$,
   $$
   \|\kappa\|_\infty \le b\|e_a\|_\infty + a\|e_b\|_\infty
   \le \left(\frac{ab}{c}+a\right)\exp\bigl(O(k\log(2+k+Y))\bigr)
   \le a\exp\bigl(O(k\log(2+k+Y))\bigr).
   $$
3. *Two-sided Euclidean quotient squeeze (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:144-153`; `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:152-157`):* In the Euclidean plane $B_{\mathbb R}$,
   $$
   \|\bar e_a\|_{\rm CB41}
   = \operatorname{dist}_B(e_a,\mathbb R\kappa)
   = \frac{\|e_a\wedge\kappa\|_{\wedge^2 B}}{\|\kappa\|_\infty}
   = \frac{a\,v_B}{\|\kappa\|_\infty}
   \le \|e_a\|_\infty.
   $$
   Substituting $v_B=(a/c)e^{O(E_k)}$, $\|\kappa\|_\infty\le a e^{O(E_k)}$, and $\|e_a\|_\infty=(a/c)e^{O(E_k)}$ ($E_k:=k\log(2+k+Y)$) squeezes both $\|\bar e_a\|_{\rm CB41}$ and $\|\kappa\|_\infty$ simultaneously from above and below:
   $$
   \log\|\kappa\|_\infty = \log a + O(E_k),\qquad
   \log\|\bar e_i\|_{\rm CB41} = \log(n_i/c) + O(E_k)\quad (i\in\{a,b,c\}).
   $$
4. *Real norm of the rational $f=1$ basis $\bar z$ (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:173`; `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:156,166`):* Dividing by $a=f(e_a)$,
   $$
   \|\bar z\|_{\rm CB41} = \frac{\|\bar e_a\|_{\rm CB41}}{a} = \frac{v_B}{\|\kappa\|_\infty}
   = \frac{\|\eta_k\|_\infty\,\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty}{\|\kappa\|_\infty},
   \qquad
   \log\|\bar z\|_{\rm CB41} = \log(a/c) - \log a + O(E_k) = -h + O(E_k).
   $$

Observe that **no finite lattice ($Q_\ell^0, M_\ell, D_k, G_*, R_*, I_k$) has entered anywhere through Step 4**. The full negative height $-h=-\log c$ comes strictly from dividing the period volume $v_B\asymp a/c$ by the relation norm $\|\kappa\|_\infty\asymp a$.

---

## 5. Complete Trace and Audit of CB100 (Real Deligne Dual Readout)

### 5.1 Real Mixed Hodge Extension $M_{\rm MHS}$ and Tate Dual $D_{\rm MHS}$

At $\infty$, AP70d constructs the real mixed Hodge extension $M_{\rm MHS}$ of the pure coefficient $V=\operatorname{Sym}^k H(1)$ (weight $-k-2$, all Hodge indices $\le-1$, $F^0 V_{\mathbb C}=0$) by $\mathbb R(0)^2$ (weight $0$) using the real regulator extension classes of the marked plane $P=\mathbb Q\eta_k+\mathbb Q x_K$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:24,90`; `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:9`):
$$
0 \longrightarrow V \longrightarrow M_{\rm MHS} \longrightarrow \mathbb R(0)^2 \longrightarrow 0.
$$
Its Tate dual $D_{\rm MHS}:=\operatorname{Hom}(M_{\rm MHS},\mathbb R(1))$ fits in the exact sequence
$$
0 \longrightarrow \mathbb R(1)^2 \longrightarrow D_{\rm MHS} \longrightarrow V^D \longrightarrow 0,
$$
where the bottom $\mathbb R(1)^2$ has pure weight $-2$ (type $(-1,-1)$) and the pure quotient $V^D=\operatorname{Hom}(V,\mathbb R(1))\cong(\operatorname{Sym}^k H)^\vee$ has pure weight $+k$ and Hodge types $(i,j)$ ($i+j=k$, both indices $\ge0$), endowed with the dual polarized Hilbert norm inherited from AP24's polarized norm on $V$ and the fixed unit Tate generator (`brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:9`).

*(Invariance under AP70's clearing factor $D_k$: Rescaling the two trivial top generators of $M_{\rm MHS}$ by $D_k$ as in `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:28,33,90` rescales the connecting vectors $b_1,b_2$ below by $D_k$, leaving their span $\operatorname{span}_{\mathbb R}(b_1,b_2)=\mathcal R_k(P_{\mathbb R})$ and its annihilator in $V^D_{\mathbb R}$ completely unchanged. Because $\|\cdot\|_{\rm Deligne}$ is defined via restriction of the pure norm on $V^D$, it is completely independent of $D_k$.)*

### 5.2 Weight-Unrestricted Deligne Point Complex $\mathscr D(N)$ and Exact Pairing

For any real MHS $N$ with real-place involution $F_\infty$, CB100 defines the two-term **weight-unrestricted** point complex in degrees $0,1$:
$$
\mathscr D(N) = \bigl[N_{\mathbb R}\oplus F^0 N_{\mathbb C} \xrightarrow{(u,v)\mapsto u-v} N_{\mathbb C}\bigr]
$$
(`brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:11-16`).

- *Cohomology of $\mathscr D(M_{\rm MHS})$ (`brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:20`):* Choose real lifts $s_1,s_2\in M_{{\rm MHS},\mathbb R}$ of the top basis. Since $F^0 V_{\mathbb C}=0$ and $F^0(\mathbb R(0)_{\mathbb C}^2)=\mathbb C^2$, each $s_j$ has a unique lift $s_j+a_j+ib_j\in F^0 M_{{\rm MHS},\mathbb C}$ with $a_j,b_j\in V_{\mathbb R}$, where $b_1,b_2$ are the AP24 untwisted regulator vectors of the two marks (independent of the real lifts $s_j\mapsto s_j+w_j$, which shifts only $a_j\mapsto a_j-w_j$). For complex coefficients $c_j=x_j+iy_j$, the imaginary part of $\sum c_j(s_j+a_j+ib_j)$ is $\sum y_j(s_j+a_j)+\sum x_j b_j$; hence modulo $M_{{\rm MHS},\mathbb R}$, the $y_j$ terms identify $is_j\equiv -ia_j\in iV_{\mathbb R}$ and the $x_j$ terms quotient by $\operatorname{span}_{\mathbb R}(ib_1,ib_2)$. Thus $H^1(\mathscr D(M_{\rm MHS}))\cong iV_{\mathbb R}/\operatorname{span}_{\mathbb R}(ib_1,ib_2)$ canonically (real dimension $\dim V_{\mathbb R}-2$ when $b_1,b_2$ are independent).
- *Cohomology of $\mathscr D(D_{\rm MHS})$ (`brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:22-29`):* Because $F^0\mathbb R(1)_{\mathbb C}=0$ and $F^{-1}\mathbb R(1)_{\mathbb C}=\mathbb R(1)_{\mathbb C}$, $F^0 D_{{\rm MHS},\mathbb C}=\{\phi\in\operatorname{Hom}_{\mathbb C}(M_{{\rm MHS},\mathbb C},\mathbb C):\phi(F^0 M_{{\rm MHS},\mathbb C})=0\}$. Hence $\lambda\in H^0(\mathscr D(D_{\rm MHS}))=D_{{\rm MHS},\mathbb R}\cap F^0 D_{{\rm MHS},\mathbb C}$ (a real-linear map $M_{{\rm MHS},\mathbb R}\to\mathbb R(1)_{\mathbb R}$ whose complexification kills $s_j+a_j+ib_j$) is characterized by
  $$
  \lambda_V(b_j) = 0,\qquad \lambda(s_j) = -\lambda_V(a_j)\qquad (j=1,2),
  $$
  where $\lambda_V=\lambda|_{V_{\mathbb R}}$. Therefore $\lambda\mapsto\lambda_V$ is **injective** on $H^0(\mathscr D(D_{\rm MHS}))$ with image precisely $\operatorname{Ann}_{V^D_{\mathbb R}}(b_1,b_2)$.
- *Exact pairing, Tate trace scalar, and $F_{\rm dR}$-invariants (`brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:18,29`):* Complex evaluation sends $[z]\in H^1(\mathscr D(M_{\rm MHS}))$ and $\lambda\in H^0(\mathscr D(D_{\rm MHS}))$ to $\lambda_{\mathbb C}(z)\bmod \mathbb R(1)_{\mathbb R}\in H^1(\mathscr D(\mathbb R(1)))=i\mathbb R(1)_{\mathbb R}$. Applying the fixed AP24 real untwisting / Tate trace convention sends $i e_{\rm Tate}$ to $1$ (half-difference convention) or $2$ (full-difference convention matching BKT (A.27) as written, `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:20`), giving a perfect pairing differing between conventions by the fixed absolute scalar $2$, never depending on the arithmetic fiber. Since $F_{\rm dR}=F_\infty\otimes c$ fixes $i e_{\rm Tate}$ (both $F_\infty$ on $\mathbb R(1)$ and $c$ on $i$ act as $-1$) and $F_\infty$ acts orthogonally on $V_{\mathbb R}$, passing to $F_{\rm dR}$-invariants preserves perfection and restricts the pairing to $V_{\rm inv}:=(iV_{\mathbb R})^{F_{\rm dR}=1}$.

### 5.3 Exact Norm Comparison $\|\lambda\|_{\rm Deligne}=\|\eta_k\|_\infty\|\lambda\|_{\rm CB98,dual}$

CB100 equips $H^0(\mathscr D(D_{\rm MHS}))^+\xrightarrow{\sim}P_{\rm reg}^\perp\subset V_{\rm inv}^\vee$ with the **subspace norm** restricted from the pure polarized dual metric on $V^D$, then restricts these functionals to the 1-dimensional indexed quotient $U_{\rm reg}/P_{\rm reg}\cong Q_{\mathbb R}$ (well-defined and 1-dimensional for every even $k\ge4$ by CB40/CB46) and equips the image with the **Hilbert quotient norm** $\|\lambda\|_{\rm Deligne}$ (`brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:33-39`):
- At $k=4$: $\dim V_{\rm inv}=3=\dim U_{\rm reg}$, so $U_{\rm reg}^\perp=0$ and $\dim H^0(\mathscr D(D_{\rm MHS}))^+=1$; restriction is an isomorphism with no extension choice (`brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:33`).
- At even $k\ge6$: $\dim V_{\rm inv}=k/2+1>3$ and $\dim H^0(\mathscr D(D_{\rm MHS}))^+=k/2-1\ge2$. Because $P_{\rm reg}\subset U_{\rm reg}\subset V_{\rm inv}$, orthogonal decomposition gives $P_{\rm reg}^\perp = (P_{\rm reg}^\perp\cap U_{\rm reg})\oplus U_{\rm reg}^\perp$ and $U_{\rm reg}=P_{\rm reg}\oplus(P_{\rm reg}^\perp\cap U_{\rm reg})$. Thus the quotient Hilbert space $P_{\rm reg}^\perp/U_{\rm reg}^\perp$ is canonically isometric to $P_{\rm reg}^\perp\cap U_{\rm reg}\cong(U_{\rm reg}/P_{\rm reg})^\vee$ (each functional on $U_{\rm reg}/P_{\rm reg}$ has a unique minimal-norm lift in $P_{\rm reg}^\perp$, vanishing on $U_{\rm reg}^\perp$). Hence for **all** even $k\ge4$,
  $$
  \|\lambda\|_{\rm Deligne} = \|\lambda\|_{(U_{\rm reg}/P_{\rm reg})^\vee}
  $$
  (in the unit Tate-trace convention; multiplied by the fixed constant $2$ or $1/2$ in the full-difference convention).

Now compare $U_{\rm reg}/P_{\rm reg}$ with $Q_{\mathbb R}=B_{\mathbb R}/K_{\mathbb R}$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:90-94`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:124`; `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:35-39`):
- For every $x\in U_{\rm reg}$, $\|\eta_k\wedge x\|_{\wedge^2 V} = \|\eta_k\|_\infty\operatorname{dist}(x,\mathbb R\eta_k)$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:92`). Thus the map $x\bmod\mathbb R\eta_k\mapsto\eta_k\wedge x$ scales every Euclidean norm by **exactly** $\|\eta_k\|_\infty$.
- Taking the subsequent quotient by $\mathbb R x_K\bmod\mathbb R\eta_k\mapsto K_{\mathbb R}=\mathbb R(\eta_k\wedge x_K)$ preserves this exact scalar factor: $\|q\|_{\rm CB41}=\|\eta_k\|_\infty\|q\|_{U_{\rm reg}/P_{\rm reg}}$ for all $q\in Q_{\mathbb R}$.
- Dualizing on $Q_{\mathbb R}^\vee$, where CB98's real benchmark norm is the exact dual of CB41's norm (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:124`), gives CB100's exact identity (`brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:38`):
  $$
  \|\lambda\|_{\rm Deligne} = \|\eta_k\|_\infty\,\|\lambda\|_{\rm CB98,dual}.
  $$

### 5.4 Direct Period Evaluation of $\|\bar z^\vee\|_{\rm Deligne}$ and Asymmetry of the Two Bounds

Evaluating at the dual basis $\bar z^\vee\in Q^\vee$ ($\bar z^\vee(\bar z)=1$, so $\bar z^\vee(\xi_a\bmod P)=a$) and substituting §4 Step 4 cancels $\|\eta_k\|_\infty$ cleanly:
$$
\|\bar z^\vee\|_{\rm Deligne}
= \frac{\|\eta_k\|_\infty}{\|\bar z\|_{\rm CB41}}
= \frac{\|\kappa\|_\infty}{\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty}
= \frac{\|b(\eta_k\wedge\xi_a)-a(\eta_k\wedge\xi_b)\|_\infty}{\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty}.
$$
- **Upper bound (uses CB46 full rank + CB9/CB36):** $\log\|\kappa\|_\infty\le\log a+O(E_k)$ and $\log\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty\ge\log(a/c)-O(E_k)$ yield $\log\|\bar z^\vee\|_{\rm Deligne}\le h+O(E_k)$.
- **Lower bound (uses AP24b alone!):** Because $\|\bar z^\vee\|_{\rm Deligne}=\|\bar z^\vee\|_{(U_{\rm reg}/P_{\rm reg})^\vee}\ge |\bar z^\vee(\xi_a\bmod P)|/\|\xi_a\|_\infty = a/\|\xi_a\|_\infty$ and AP24b (§1.5) gives $\|\xi_a\|_\infty\le(a/c)e^{O(E_k)}$, we immediately obtain $\log\|\bar z^\vee\|_{\rm Deligne}\ge h-O(E_k)$ without even invoking CB46.

Together, unconditionally from the periods, for every even $k\ge4$,
$$
\log\|\bar z^\vee\|_{\rm Deligne} = h + O\bigl(k\log(2+k+Y)\bigr),
$$
and the real correction term between CB100 and CB98 is precisely $-\log\|\eta_k\|_\infty = -(k/2+1)\log Y + O(k\log(2+k)) = O(k\log(2+k+Y))$ (§1.5; `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:41,47`).

### 5.5 Verification of CB100's Absolute-Hodge Obstruction (§3)

In `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:52-60`, CB100 checks whether $\mathscr D(D_{\rm MHS})$ can be replaced by ordinary weight-respecting MHS morphisms $\operatorname{Hom}_{\rm MHS_{\mathbb R}}(\mathbb R(0), D_{\rm MHS})$:
- For every $k\ge2$, $V^D$ has pure weight $+k>0$ and $\mathbb R(1)^2$ has pure weight $-2\le0$, so $W_0 D_{\rm MHS}=\mathbb R(1)^2$.
- Any MHS morphism $\mathbb R(0)\to D_{\rm MHS}$ preserves $W_0$, hence lands in $\mathbb R(1)^2$, and preserves $F^0$; since $F^0\mathbb R(0)_{\mathbb C}=\mathbb C$ while $F^0\mathbb R(1)_{\mathbb C}^2=0$, every such morphism is identically zero:
  $$
  \operatorname{Hom}_{\rm MHS_{\mathbb R}}(\mathbb R(0), D_{\rm MHS}) = 0.
  $$
This holds before and after $F_{\rm dR}$-invariants. Hence CB100's nonzero dual readout genuinely depends on forgetting weights in the point complex $\mathscr D(D_{\rm MHS})$, and does **not** identify $H^0(\mathscr D(D_{\rm MHS}))^+$ with a global compact-support motivic realization in degree $2$ (`brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:18,50,60`).

---

## 6. Explicit Circularity Audit and Interface with Rounds 024–025

### 6.1 Exact Decomposition of CB98 and CB100 Degree Identities

Attach finite lattices to $Q$ and $Q^\vee$ as in CB41, AP70, CB98, and CB100:
1. **Unscaled indexed global lattice $Q_\ell^0$ (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:110,124-128`; `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:47-52`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:49-53,105`):**
   $Q_\ell^0=\operatorname{im}(\eta_k\wedge\Lambda_\ell^U\to Q_{\mathbb Q_\ell})=G_\ell\cap Q_{\mathbb Q_\ell}=\ell^{a_\ell}\mathbb Z_\ell\bar z$. By AP19–20/CB2 (`brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:53-75`; `brox/main/research/grh-comparison/03-C05-audit-and-lattice-bridge.md:26-29`) and $f(\eta\wedge g_i)\in\frac13\mathbb Z$ with gcd dividing $3$, $D_k u_0^{-1}\mathbb Z_\ell\bar z\subset Q_\ell^0\subset G_*^{-1}u_0^{-1}\mathbb Z_\ell\bar z$ ($u_0\in\{1,3\}$), so $\left|\sum_\ell a_\ell\log\ell\right|\le\max(\log D_k,\log G_*)+\log3 = O(k\log(2+k)+\log(2+h))$ (or $O_{C_0}(D_{\rm fam}\log D_{\rm fam})$ using the three witness depths $(D_{\rm fam},e,D_{\rm fam})$ in `rounds/025/Family.md:58`).
2. **Prescribed one-layer conductor scaling ($R_*$ enters HERE, nowhere in the periods):**
   - Primal modified line (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:112`): $M_{{\rm line},\ell}:=\ell^{\mathbf1_{\ell\ \rm active}}Q_\ell^0$. Its $\mathbb Z$-generator is $R_*(\prod_\ell\ell^{a_\ell})\bar z$, so
     $$
     \log\operatorname{covol}(M_{\rm line}) = \log R_* + \sum_{\text{all }\ell} a_\ell\log\ell + \log\|\bar z\|_{\rm CB41} = \log R_* - h + O\bigl(k\log(2+k+h)+\log D_k+\log G_*\bigr)
     $$
     (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:175`; `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:166`).
   - Dual boundary readout line (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:67-74,85-86,105-122`): At active $\ell$, $D_\ell^{\rm bdy}=\ell^{t_\ell}\mathbb Z_\ell\bar z^\vee$ with $t_\ell=\operatorname{ord}_{L_\ell}(\operatorname{loc}_\ell(\bar z))$, and CB98 defines the scaled sublattice $D_{{\rm bdy},\ell}:=\ell^{-1}D_\ell^{\rm bdy}$ (active $\ell$) and $D_{{\rm bdy},\ell}:=D_\ell^{\rm full}=(Q_\ell^0)^\vee=\ell^{-a_\ell}\mathbb Z_\ell\bar z^\vee$ (inactive $\ell$) inside $M_{{\rm line},\ell}^\vee$. Its index in $M_{\rm line}^\vee$ is $I_k:=\prod_{\ell\ \rm active}\ell^{a_\ell+t_\ell}$ ($a_\ell+t_\ell\ge0$, invariant under $\bar z\mapsto\ell^c\bar z$, `rounds/025/Status.md:10`).
3. **Exact direct expansion of $\widehat{\deg}(D_{{\rm bdy},{\rm Deligne}})$ (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:129-131`; `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:46-48`):**
   Using $\widehat{\deg}(L)=-\log\operatorname{covol}(L)$ for a rank-1 metrized lattice and the global $\mathbb Z$-generator $v_D=R_*^{-1}(\prod_{\rm active}\ell^{t_\ell})(\prod_{\rm inactive}\ell^{-a_\ell})\bar z^\vee$,
   $$
   \begin{aligned}
   \widehat{\deg}\bigl(D_{{\rm bdy},{\rm Deligne}}\bigr)
   &= -\log\|v_D\|_{\rm Deligne}
    = \underbrace{\log R_*}_{\text{prescribed }\ell^{-1}\text{ scaling}}
      - \underbrace{\sum_{\ell\ \rm active} t_\ell\log\ell + \sum_{\ell\ \rm inactive} a_\ell\log\ell}_{\text{finite cohomology lattices}}
      - \underbrace{\log\|\bar z^\vee\|_{\rm Deligne}}_{\text{periods: }h+O(E_k)} \\
   &= \log\operatorname{covol}(M_{\rm line}) - \log I_k - \log\|\eta_k\|_\infty \\
   &= \log R_* - h - \log I_k + O\bigl(k\log(2+k+h)+\log D_k+\log G_*\bigr).
   \end{aligned}
   $$
   Without the prescribed $\ell^{-1}$ scaling at active $\ell$, $\log R_*$ disappears identically: $\widehat{\deg}(D^{\rm full}_{\rm Deligne}) = -h + O(E)$ and $\log\operatorname{covol}(Q^0_{\rm CB41}) = -h + O(E)$.

### 6.2 Provenance and Non-Circularity Ledger

| Quantity / Step | Exact `the source notes` source(s) | Uses $I_k$? | Uses $R_*$? | Uses desired radical ineq.? | Layer / Status |
|---|---|---|---|---|---|
| $Y=K(1-a/c)/K(a/c)$, $\pi Y=h_\infty+O(1)$, $Y=O(1+h)$ | `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:28,73`; `brox/d7b5a1c8/research/additive-period-geometry/07-full-regulator-and-stable-hodge.md:105` | No | No | No | Layer 1: unconditional from periods |
| $\mathcal R_k(T)=s_k P_k(T)$, polarized norm $A_{\rm area}^{j-i}/\binom{k}{i}$ | `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:9-22,30-33`; `brox/main/research/grh-comparison/05-full-support-real-metric.md:5` | No | No | No | Layer 1: pinned BKT/Kings input |
| $A_k^{-1}$ normalization, $\|\eta_k\|_\infty\asymp_k Y^r$, $\log\|\xi_a\|_\infty=-h_\infty+O(E_k)$ | `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:29-30,61`; `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:40-71` | No | No | No | Layer 1: unconditional given AP24 |
| $\log\|e_i\|_\infty=\log(n_i/c)+O(E_k)$ ($i\in\{a,b,c\}$, $k\ge4$) | `brox/main/research/grh-comparison/05-full-support-real-metric.md:19-64`; `brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:17,24-90,111` | No | No | No | Layer 1: established real analysis |
| CB46: $\log\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty=-h_\infty+O(E_k)$ (all even $k\ge4$) | `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:9-104`; `brox/main/research/grh-comparison/27-all-weight-real-rank.md:7-138` + scripts | No | No | No | Layer 1: established analysis + exact interval cert. |
| CB41/CB43 real norms: $\log\|\kappa\|_\infty=\log a+O(E_k)$, $\log\|\bar z\|_{\rm CB41}=-h+O(E_k)$ | `brox/main/research/grh-comparison/22-marked-rank-two-arithmetic-quotient.md:15-18`; `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:137-153,173`; `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:150-157` | No | No | No | Layer 1: pure Euclidean algebra on periods + $a+b=c$ |
| CB100: $\|\lambda\|_{\rm Deligne}=\|\eta_k\|_\infty\|\lambda\|_{\rm CB98,dual}$, $\log\|\bar z^\vee\|_{\rm Deligne}=h+O(E_k)$ | `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:90-94`; `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:9-41` | No | No | No | Layer 1: pure Hodge/Hilbert algebra on periods |
| CB100 §3: $\operatorname{Hom}_{\rm MHS_{\mathbb R}}(\mathbb R(0),D_{\rm MHS})=0$ ($k\ge2$) | `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:52-60` | No | No | No | Layer 1: established MHS linear algebra |
| $Q_\ell^0=\ell^{a_\ell}\mathbb Z_\ell\bar z$, $|\sum a_\ell\log\ell|=O(k\log(2+k)+\log(2+h))$ | `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:53-75`; `brox/main/research/grh-comparison/03-C05-audit-and-lattice-bridge.md:26-29`; `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:110,126`; `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:47-52` | No | No | No | Layer 2a: conditional on AP19–20/AP70 étale lattices |
| $I_k=\prod_{\ell\ \rm active}\ell^{a_\ell+t_\ell}$ and $t_\ell\ge1$ on squarefree family | `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:85-86,105-120`; `rounds/024/Result.md:7-45`; `rounds/025/Family.md:53-56` | Defines $I_k$ | No | No | Layer 2a: conditional on AP34/AP63/AP65/CB25/CB98 |
| $M_{{\rm line},\ell}=\ell^{\mathbf1_{\rm act}}Q_\ell^0$, $D_{{\rm bdy},\ell}=\ell^{-1}D_\ell^{\rm bdy}$ (active $\ell$) | `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:112`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:108-114,122` | In $D_{\rm bdy}$ | **Prescribed** | No | Layer 2b: accounting scaling, not free integral class |
| Family upper bound $\deg\bigoplus_k D_k^{\rm bdy}\le -5h/6+O_{C_0}(h^{4/5})$ | `rounds/025/Family.md:5-6,58-74` (via trivial $R_*\le 2PB/\ell^{e-1}$) | Yes (lower bound) | Yes (trivial upper bound) | No | Layer 2c: valid conditional obstruction (upper bound only) |
| Any claimed lower bound $\widehat{\deg}(M^\vee_{\rm Deligne})\ge-\epsilon h-C_\epsilon$ or $\widehat{\deg}(D_{{\rm bdy},{\rm Deligne}})\ge-\epsilon h-C_\epsilon$ | Warned as **missing** at `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:178`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:134`; `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:50` | Would bound $I_k$ | **Equivalent to radical bound** | **CIRCULAR IF ASSUMED** | Layer 3: open independent problem |

### 6.3 Concrete Circularity Traps Audited (Including `rounds/025/Hint.md` and `Status.md`)

1. **Trap 1 — Misdiagnosing CB43's real metric as circular via $Q^0$ (`rounds/025/Hint.md:25`):** `rounds/025/Hint.md:25` claims *"the CB43 quotient identity normalizes the real metric through that same lattice [$Q^0$]"*. Our trace (§4–§5) disproves that claim: both $\|\bar z\|_{\rm CB41}$ and $\|\bar z^\vee\|_{\rm Deligne}$ come strictly from Layer 1 (periods + $f$), with zero dependence on $Q^0$, $I_k$, or $R_*$.
2. **Trap 2 — Re-reading the tautological degree identity as a lower bound (`brox/main/research/grh-comparison/23-weight-four-real-quotient.md:178`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:134`; `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:50`):** Removing $I_k$ (passing from $D_{\rm bdy}$ to $M_{\rm line}^\vee$, i.e. $\ell^{-1}$-scaled $D^{\rm full}$) gives $\widehat{\deg}(M^\vee_{\rm Deligne}) = \log R_* - h + O(E)$. That identity is a **recalculation** of the prescribed finite scaling minus the period height; asserting a sublinear lower bound on it is equivalent to asserting the desired radical inequality itself.
3. **Trap 3 — Treating the prescribed $\ell^{-1}$ conductor scaling as free integral cohomology (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:122`):** Without the external division by $\ell$ at active primes, neither $D^{\rm full}$ nor $D^{\rm bdy}$ produces $+\log R_*$.
4. **Trap 4 — Upgrading the Family upper bound on $\log R_*-h$ to an asymptotic equality (`rounds/025/Status.md:10` vs `rounds/025/Hint.md:17`):** In `rounds/025/Family.md:62`, $R_*\le 2PB/\ell^{e-1}$ uses only $B\le 2D_{\rm fam}n^{D_{\rm fam}-1}$ and $\operatorname{ord}_\ell B=e$; it gives only $\log R_*-h\le (\log n)/3+O(D_{\rm fam}\log D_{\rm fam})$, which validly bounds $\deg D_k^{\rm bdy}$ from **above**. Replacing it by $\approx +(\log n)/3$ (`rounds/025/Hint.md:17`) would silently assume a lower bound on $\operatorname{rad}(B/\ell^e)$ (a radical inequality).
5. **Trap 5 — Ignoring the conormal/marked-plane cost and point-complex gap (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:96`; `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:18,50,60`):** Because $\log\|\kappa\|_\infty=\log a+O(E_k)$ is built directly into $\|\bar z^\vee\|_{\rm Deligne}=\|\kappa\|_\infty/\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty$, pure-coefficient slope positivity cannot pass to the quotient without paying the marked-plane cost; and $\mathscr D(D_{\rm MHS})$ is a weight-unrestricted point complex not compared to global compact-support cohomology (with the naive MHS degree-0 replacement killed by $\operatorname{Hom}_{\rm MHS_{\mathbb R}}(\mathbb R(0),D_{\rm MHS})=0$).

---

## 7. Complete `the source notes` Citation Index

1. `brox/d7b5a1c8/research/additive-period-geometry/02-architecture-and-higgs.md:27,30` — Legendre curve $E_x$ and height benchmark (AP4a).
2. `brox/d7b5a1c8/research/additive-period-geometry/07-full-regulator-and-stable-hodge.md:105` — Complete elliptic integral period basis $K(x),K(1-x)$ (AP16).
3. `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:5,11,15,27-35,47,49,53-75` — Higher Eisenstein classes, Bernoulli matrix $A_k$, inverse $A_k^{-1}$, and global lattice $\Lambda_\ell$ (AP19–20).
4. `brox/d7b5a1c8/research/additive-period-geometry/11-real-eisenstein-metric.md:5,9-24,28,30-37,40-73` — Real Eisenstein–Kronecker regulator $\mathcal R_k(T)=s_k P_k(T)$, polarized Hodge norm $A^{j-i}/\binom{k}{i}$, $\pi Y=h_\infty+O(1)$, and colliding bound (24.1) (AP24a–b).
5. `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:24-28,33,47-52,90-96` — Marked plane $P$, exact finite quotient $Q_\ell^0$ (70.3), real mixed extension $M_{\rm MHS}$, Euclidean wedge identity (AP70b,d).
6. `brox/main/research/grh-comparison/03-C05-audit-and-lattice-bridge.md:26-29,44-46` — Sharper lattice inclusions (CB2) and real-place dimension $k/2+1$ (CB3).
7. `brox/main/research/grh-comparison/05-full-support-real-metric.md:5,7,19-64,93` — BKT check, theta convexity $A_r(Y)\ge0$, sign separation, and $\|e_a\|_\infty$ (CB9).
8. `brox/main/research/grh-comparison/07-geometric-collision-line.md:5,25` — Notation $s=\min(a,b)$ and collision divisor $A$ (CB13).
9. `brox/main/research/grh-comparison/21-all-channel-exterior-switching.md:9-17,24-90,111-113` — Alternative exterior minors $\|e_b\|_\infty,\|e_c\|_\infty$ for even $k\ge4$ (CB36–37).
10. `brox/main/research/grh-comparison/22-marked-rank-two-arithmetic-quotient.md:9-18` — Plane $B$, linear form $f(e_a)=a,f(e_b)=b,f(e_c)=-c$, kernel $K$, quotient $Q$ (CB38).
11. `brox/main/research/grh-comparison/23-weight-four-real-quotient.md:7-104,110-128,137-153,164-178` — Weight-4 full real rank (CB40) + `check_real_quotient.py`, quotient metric, $M_{\rm line}$, (41.1)–(41.4) (CB41).
12. `brox/main/research/grh-comparison/24-growing-weight-real-rank.md:17-30,43,47,140,148-169` — Growing-weight real rank, saddle bound, and quotient comparison (CB42–43).
13. `brox/main/research/grh-comparison/27-all-weight-real-rank.md:3,7-14,18-142` — All-weight real regulator rank for even $k\ge4$, (46.1)–(46.3), and `check_real_rank_all.py` (CB46).
14. `brox/main/research/grh-comparison/check_real_rank_all.py:1-84` and `brox/main/research/grh-comparison/check_real_quotient.py:1-63` — Exact $2^{-64}$ integer interval certificates (independently replayed, SHA-256 verified).
15. `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:49-53,67-74,85-86,105-134` — Saturated $Q_\ell^0$, compact-support boundary ideal, index $I_k$, dual benchmark metric, degree identity (CB98).
16. `brox/main/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md:3,9-62` — Dual mixed structure $D_{\rm MHS}$, weight-unrestricted $\mathscr D(N)$, exact norm comparison $\|\lambda\|_{\rm Deligne}=\|\eta\|\|\lambda\|_{\rm CB98,dual}$, degree identity, and $\operatorname{Hom}_{\rm MHS_{\mathbb R}}(\mathbb R(0),D_{\rm MHS})=0$ (CB100).
17. `rounds/024/Result.md:7-45`, `rounds/024/Growing.md:41`, `rounds/025/Family.md:3-6,14,37,47,53-74`, `rounds/025/Status.md:10`, `rounds/025/Hint.md:9,17,25` — Growing-band squarefree boundary-index construction and circularity interface.
