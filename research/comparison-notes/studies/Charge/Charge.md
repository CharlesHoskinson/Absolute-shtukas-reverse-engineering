# Audit of `rounds/083/Bridge.md` against IR47 and IR58 (Task Charge)

- Primary target: `rounds/083/Bridge.md:1-20`
- Upstream local/global trace chain: `rounds/083/Global.md:1-27`, `rounds/083/Minimum.md:1-36`, `rounds/083/Recompute.md:1-15`, `rounds/083/check.py:1-71`, `rounds/083/residue.py:1-62`, `rounds/081/Tower.md:1-18`, `rounds/081/Quotient.md:1-41`, `rounds/082/Visibility.md:1-50`, `formal/TraceExtension.lean:1-39`
- Independent branch targets: `brox/d9acfe0d/research/independent/49-logarithmic-lines.md:1-194` (IR47), `brox/3b5ce7ab/research/independent/60-residue-tensors.md:1-282` (IR58)
- Status context: `rounds/083/Status.md:1-7`, `rounds/088/Status.md:1-13`

No multi-page PDF is cited by `Bridge.md` or used in this audit. Every computational verification in `studies/Charge/Charge.py` uses Python standard-library exact arithmetic (`int`, `fractions.Fraction`, zero floating-point operations) and matches the statements below 1-for-1. No inference from finite samples is used in any proof.

---

## Main claim

`rounds/083/Bridge.md:3` leaves the existence of the point-field lattice evaluation as an explicit premise ("Require this evaluation on the point-field lattice to be defined") and sketches the local length comparison in six lines (`Bridge.md:9`). Auditing `Bridge.md` line-by-line against `IR47` and `IR58` yields the following exact picture:

1. **Evaluation existence is discharged as a scoped theorem (Theorem 1 below).** Let $(X, D)$ be a smooth proper variety of dimension $a \ge 1$ over a number field $k$ with reduced normal crossings divisor $D$ (in particular, any smooth proper log curve $a = 1$ with reduced effective divisor $D$). Let $S$ be a finite set of places of $k$ containing:
   - (H1) all archimedean places of $k$;
   - (H2) all finite places of $k$ ramified over $\mathbb{Q}$ (so $\mathcal{O}_{k, S}$ is étale/unramified over $\mathbb{Z}$);
   - (H3) all finite places of bad reduction for a chosen smooth proper model $(\mathcal{X}, \mathcal{D})/\mathcal{O}_{k, S}$ with relative normal crossings divisor $\mathcal{D}$ (for a curve: $\mathcal{X}/\mathcal{O}_{k, S}$ smooth proper of relative dimension $1$ and $\mathcal{D}/\mathcal{O}_{k, S}$ finite étale);
   - (H4) all finitely many finite places where the adelic cotangent lattice $E_v^0$ of `IR58:26` differs from the model lattice $\mathcal{P}^* \Omega^1_{\mathcal{X}/\mathcal{O}_{k, S}}(\log \mathcal{D})$.

   Then for **every** finite extension $F/k$ (including wildly ramified extensions), **every** point $P \in (X \setminus D)(F)$, **every** finite place $v \notin S_F$ of $F$ lying over $v_0 \notin S$, and **every** $F$-rational subspace $U \subseteq E = P^* \Omega^1_{X/k}(\log D)$, the canonical Kato logarithmic pullback map
   $$\mathrm{ev}_v : E_v^0 = \mathcal{P}^* \Omega^1_{\mathcal{X}/B_0}(\log \mathcal{D}) \longrightarrow H^0(C_v^\bullet)$$
   **exists canonically** (with marked target $H^0(C_v^\bullet)^{\mathrm{log}} \cong C/(\pi f'(\pi))\,d\log\pi$ at contacts and unmarked target $H^0(C_v^\bullet)^{\mathrm{ord}} \cong C/(f'(\pi))\,d\pi$ away from contacts).

2. **Independence of good log charts, integral lifts, uniformizers, polynomial lifts, and lattice bases holds strictly — including when $p \mid n$ and at wild places ($p \mid e_v$) (Theorem 1(b)–(e)).**
   - Two clarifications to `Bridge.md:3` are required for full rigor:
     - **Clarification A (Omitted set vs `IR58:26` bounded adelic changes):** `IR58:26` permits bounded adelic modifications of $E_v^0$, while `Bridge.md:3` states "with the same omissions throughout." Hypothesis (H4) must be explicitly included in $S$; altering $E_v^0$ at a non-omitted place breaks either integrality of $\mathrm{ev}_v$ or $b_v \le \ell_v$ (Failure Counterexample NC-4).
     - **Clarification B ("Using integral lifts of log forms", `Bridge.md:3`):** When $P$ is defined over a proper subfield of $F_v$ (for example $P \in X(k)$ viewed over a ramified extension $F/k$), the ring map $\mathcal{P}^* : \mathcal{O}_{\mathcal{X}, x_0} \to C$ is not surjective, so an arbitrary fiber vector $\omega \in E_v^0$ need not lift to a single section in $\Omega^1_{\mathcal{X}/B_0}(\log \mathcal{D})_{x_0}$. Instead, $\omega$ is a $C$-linear combination of pullbacks of local integral basis log forms, and $\mathrm{ev}_v(\omega)$ is completely independent of the presentation (including independent of any two local integral lifts agreeing at the generic fiber $P$, since $E_v^0 \hookrightarrow E_{F_v}$ is injective).

3. **Tower compatibility and a minor precision repair in `IR47:111-115` (Theorem 2).** Pulling back $\mathcal{P}$ along a finite extension $B/C$ of relative index $r = e_{w/v}$ commutes with the `IR47 §3` tower injection $H^0(C_v^\bullet) \otimes_C B \hookrightarrow H^0(C_w^\bullet)$, giving $\ell_w = r \ell_v$. In `IR47:111-112`, differentiating $\pi_v = -\pi_w^r / h(\pi_w)$ inside the *relative* module $C_{w/v}$ kills $d(c_j)$ for $c_j \in C_{\mathrm{ur}}$, yielding the exact relation $\pi_w^{1-r} g'(\pi_w) d\log\pi_w = 0$; inside the *absolute* module $H^0(C_w^\bullet)$ over $W_w$, differentiating the $C_{\mathrm{ur}}$-coefficients of $h(X)$ multiplies $d\log\pi_v$ by a nontrivial principal unit $u_{\mathrm{left}} = 1 + \frac{\pi_v \sum_j \pi_w^j C_j'(\pi_v)}{h(\pi_w)} \in 1 + \pi_v B \subset B^\times$ (explicitly verified in `Charge.py` Suite 3a, where $u_{\mathrm{left}} \not\equiv 1 \pmod{\pi_w^{12}}$). Because $u_{\mathrm{left}}$ is a unit, the exact sequence `IR47:102-104`, the colength $d_{w/v} - r + 1$, and $\ell_w = r\ell_v$ remain completely valid.

4. **All local and global inequalities in `Bridge.md:7,13-14,18` are proved (Theorem 1(f) and Theorem 3).**
   - Locally: $b_v = 1 \implies \ell_v = d_v + 1 \ge e_v$ (exact equality!), and $b_v = 0 \implies 0 \le \ell_v \le d_v$ (sharp at both $0$ and $d_v$, including at contacts with $p \mid n$). Hence $b_v \le \ell_v \le d_v + b_v$ holds everywhere outside $S_F$.
   - Globally: for $Z_{\mathrm{alg}} := [F:\mathbb{Q}]^{-1} \sum_{v \notin S_F} e_v G_{p_v, k_v}(\ell_v / e_v) \log Nv$, the bounds
     $$R \le D \le R + \delta, \qquad Z_{\mathrm{alg}} \le D, \qquad R - \sum_{b_v=1} \frac{\log Nv}{(p_v - 1)[F:\mathbb{Q}]} \le Z_{\mathrm{alg}},$$
     $$(1 - \eta) R - \sum_{p < 1 + 1/\eta} \frac{\log p}{p - 1} \le Z_{\mathrm{alg}} \le R + \delta \qquad (\forall \eta > 0)$$
     hold **unconditionally** (and even prime-by-prime in exact $\mathbb{Q}$-coefficients of $\log p$). Moreover, for $p_v \ge 3, e_v \ge 2$, the local loss vanishes ($e_v G_{p_v, k_v}(1) \ge 2(p_v-2)/(p_v-1) \ge 1$), and for $p_v = 2$, $G_{2,k}(1) = \frac{1 + 2^{1-2k}}{3} > \frac{1}{3}$.
   - **Conditional boundary:** Equating $Z_{\mathrm{alg}}$ with the actual minimum trace degree $Z$ over finite extensions $L/F$ depends on `Global.md:3-9` and `Minimum.md:3-36` (which depend on `HQ1`, `IR55 §4.2`, `IR56 §6.1`, and `Visibility.md`). Nothing in `Bridge.md` proves `IR58`'s scalar hypothesis `(S)`, bounds the archimedean degree in `IR58 (3)`, or closes `P0`.

5. **Sharpness of all hypotheses (Section 6, NC-1 through NC-6).** Dropping any of (H2) unramified base, (H3) good reduction of divisor, (H3) smooth reduction of curve, (H4) saturated model lattice, the choice of `IR58` charge $R$ over `IR47` raw contact count $N^{(1)}$, or the small-prime error sum $\sum_{p < 1 + 1/\eta} \frac{\log p}{p-1}$ produces an explicit failure counterexample, all 6 verified with zero floats in `Charge.py`.

---

## 2. Exact Definitions and Canonical Identification of the IR47 Target

Let $k$ be a number field, $v_0$ a finite place of $k$ lying over a rational prime $p$ and **unramified** over $\mathbb{Q}$ (H2). Set $B_0 := \mathcal{O}_{k, v_0} = W(\kappa_{v_0})$, a finite unramified (hence finite étale) extension of $\mathbb{Z}_p$.

Let $F/k$ be a finite extension and $v \mid v_0$ a place of $F$ with completion $F_v$, valuation ring $C := \mathcal{O}_{F,v}$, maximal ideal $\mathfrak{m}_v = (\pi)$, residue field $\kappa_v$ of cardinality $Nv = p^{f_v}$, absolute ramification index $e_v$, maximal unramified subring $W := W(\kappa_v) \subset C$, monic Eisenstein polynomial $f(T) \in W[T]$ of $\pi$ over $W$, and absolute different exponent $d_v := v_\pi(f'(\pi))$.

Because $B_0 = W(\kappa_{v_0})$ and $W = W(\kappa_v)$ are finite étale over $\mathbb{Z}_p$, their Kähler differential modules vanish identically:
$$\Omega^1_{B_0/\mathbb{Z}_p} = 0, \qquad \Omega^1_{W/\mathbb{Z}_p} = 0, \qquad \Omega^1_{W/B_0} = 0.$$
By the first fundamental exact sequence of Kähler differentials for $\mathbb{Z}_p \to B_0 \to W \to C$, the natural maps are canonical isomorphisms:
$$\Omega^1_{C/\mathbb{Z}_p} \xrightarrow{\;\sim\;} \Omega^1_{C/B_0} \xrightarrow{\;\sim\;} \Omega^1_{C/W} \cong C/(f'(\pi))\,d\pi,$$
matching `IR47:81-86` (`H^0(C_v^\bullet)^{\mathrm{ord}}`, of $C$-length $d_v$).

For the marked trait, equip $\operatorname{Spec} B_0$ with the trivial log structure $\mathcal{M}_{B_0} = B_0^\times$ and $\operatorname{Spec} C$ with the divisorial log structure of the closed point $\mathcal{M}_C^{\mathrm{log}} := (C \setminus \{0\} \hookrightarrow C)$ (cf. `Quotient.md:25-29` and `IR47:82-86`).

**Lemma 2.1 (Canonical identification of the marked IR47 target).** *There is a canonical $C$-module isomorphism*
$$\Omega^1_{(C, \mathcal{M}_C^{\mathrm{log}})/(B_0, B_0^\times)} \xrightarrow{\;\sim\;} \Omega^1_{(C, \mathcal{M}_C^{\mathrm{log}})/(W, W^\times)} \xrightarrow{\;\sim\;} C/(\pi f'(\pi))\,d\log\pi = H^0(C_v^\bullet)^{\mathrm{log}},$$
*which is cyclic of $C$-length $d_v + 1$. Its canonical reduction modulo $\mathfrak{m}_v$,*
$$\operatorname{Res}_v : H^0(C_v^\bullet)^{\mathrm{log}} \longrightarrow H^0(C_v^\bullet)^{\mathrm{log}}/\mathfrak{m}_v H^0(C_v^\bullet)^{\mathrm{log}} \xrightarrow{\;\sim\;} \kappa_v, \qquad d\log\pi \longmapsto 1,$$
*is independent of the choice of uniformizer $\pi$ of $C$.*

*Proof.* By Kato's universal presentation of logarithmic Kähler differentials, $\Omega^1_{(C, C\setminus\{0\})/(B_0, B_0^\times)}$ is the quotient of $\Omega^1_{C/B_0} \oplus (C \otimes_{\mathbb{Z}} F_v^\times)$ by the $C$-submodule generated by $dm - m\,d\log m$ ($m \in C\setminus\{0\}$) and $d\log b$ ($b \in B_0^\times$). Since $\Omega^1_{W/B_0} = 0$, every $B_0$-derivation $D: C \to N$ vanishes on $W$, hence also kills $d\log w = w^{-1} dw$ for all $w \in W^\times$; thus base-changing the trivial base log structure from $B_0$ to $W$ leaves the universal object unchanged. Writing any $m \in C\setminus\{0\}$ uniquely as $m = \pi^n u$ ($n \ge 0$, $u \in C^\times$), we have $d\log m = n\,d\log\pi + u^{-1} du$, and $d(\pi^n u) = \pi^n du + n u \pi^{n-1} d\pi = m\,d\log m$ holds automatically once $d\pi = \pi\,d\log\pi$ and $d\log u = u^{-1} du$. In $C = W[T]/(f(T))$, every $x = X(\pi)$ satisfies $dx = X'(\pi)\,d\pi = \pi X'(\pi)\,d\log\pi$, and the sole relation $f'(\pi)\,d\pi = 0$ of $\Omega^1_{C/W}$ becomes $\pi f'(\pi)\,d\log\pi = 0$.

Conversely, for any $C$-module $N$ and $\omega \in N$ with $\pi f'(\pi)\omega = 0$, defining $D(X(\pi)) := \pi X'(\pi)\omega$ is well-defined because if $X_1(\pi) = X_2(\pi)$ then $X_1 - X_2 = f Q$ in $W[T]$, giving $\pi(X_1'(\pi) - X_2'(\pi))\omega = Q(\pi)\cdot \pi f'(\pi)\omega = 0$; defining $\delta(\pi^n u) := n\omega + u^{-1} D(u)$ satisfies $\delta(m_1 m_2) = \delta(m_1) + \delta(m_2)$, $D(m) = m\,\delta(m)$, and $\delta(W^\times) = 0$. By universal property, $\Omega^1_{(C, \mathcal{M}_C^{\mathrm{log}})/(W, W^\times)} \cong C/(\pi f'(\pi))\,d\log\pi$. Since $C$ is a DVR with $v_\pi(\pi f'(\pi)) = 1 + d_v$, the ideal $(\pi f'(\pi)) = (\pi^{d_v + 1}) \subseteq (\pi)$ gives length $d_v + 1 \ge 1$.

For uniformizer independence of $\operatorname{Res}_v$: let $\tilde{\pi} = \alpha \pi$ with $\alpha = A(\pi) \in C^\times$ ($A \in W[T]$). Then
$$d\log\tilde{\pi} = d\log\pi + \frac{d\alpha}{\alpha} = \lambda\,d\log\pi, \qquad \lambda := 1 + \pi\frac{A'(\pi)}{\alpha} \in 1 + \pi C \subset C^\times.$$
Because $\lambda \equiv 1 \pmod{\pi}$, $d\log\tilde{\pi} \equiv d\log\pi \pmod{\mathfrak{m}_v H^0(C_v^\bullet)^{\mathrm{log}}}$, so $\operatorname{Res}_v(d\log\tilde{\pi}) = 1 = \operatorname{Res}_v(d\log\pi)$. Moreover, for any $t = \pi^n u = \tilde{\pi}^n \tilde{u}$ with $\tilde{u} = u \alpha^{-n}$, the chain rule yields
$$\left(n + \tilde{\pi}\frac{\tilde{U}'(\tilde{\pi})}{\tilde{u}}\right)\lambda \equiv n + \pi\frac{U'(\pi)}{u} \pmod{\pi f'(\pi)}. \qquad \square$$

*(Exact arithmetic check: `Charge.py` Suite 1 runs 2,583 exact checks over 18 traits — unramified, tame, wild including $T^4 - 2$ ($d_v = 11$) and $T^4 + 2T + 2$ ($d_v = 4$) at $p=2$, $T^3 - 3$ ($d_v = 5$) and $T^3 + 3T + 3$ ($d_v = 3$) at $p=3$, $T^5 - 5$ ($d_v = 9$) and $T^5 + 5T + 5$ ($d_v = 5$) at $p=5$, and unramified degree-2 bases $W(\mathbb{F}_4), W(\mathbb{F}_9), W(\mathbb{F}_{25})$ — verifying polynomial lift invariance and exact uniformizer-change identity via explicit minimal polynomials $\tilde{f}(\tilde{T})$.)*

---

## 3. Theorem 1: Evaluation Existence, Chart/Lift/Lattice Invariance, and Local Length Bounds

**Theorem 1 (Scoped Existence, Invariance, and Local Comparison).** *Let $(X, D)$ be a smooth proper variety of dimension $a \ge 1$ over a number field $k$ with reduced normal crossings divisor $D$. Let $S$ be a finite set of places of $k$ satisfying (H1)–(H4), with smooth proper model $(\mathcal{X}, \mathcal{D})/\mathcal{O}_{k, S}$ of relative normal crossings over the unramified base $\mathcal{O}_{k, S}$. Let $F/k$ be any finite extension (tame or wild), $P \in (X \setminus D)(F)$, $v \notin S_F$ a finite place of $F$ above $v_0 \notin S$, $C = \mathcal{O}_{F,v}$, $E_v^0 = \mathcal{P}^* \Omega^1_{\mathcal{X}/B_0}(\log \mathcal{D})$, and $U \subseteq E = P^* \Omega^1_{X/k}(\log D)$ an $F$-rational subspace with saturated lattice $U_v^0 := U_{F_v} \cap E_v^0$. Let $\epsilon_v = 1$ if the unique integral point $\mathcal{P} : \operatorname{Spec} C \to \mathcal{X}$ meets $\mathcal{D}$ at $x_0 = \mathcal{P}(\mathfrak{m}_v)$, and $\epsilon_v = 0$ otherwise. Then:*

*(a) **(Canonical existence)** $\mathcal{P}$ upgrades canonically to a morphism of log schemes $(\operatorname{Spec} C, \mathcal{M}_C) \to (\mathcal{X}, \mathcal{M}_{\mathcal{X}})$ over $(\operatorname{Spec} B_0, B_0^\times)$, where $\mathcal{M}_C = C\setminus\{0\}$ if $\epsilon_v = 1$ and $\mathcal{M}_C = C^\times$ if $\epsilon_v = 0$. Functoriality of Kato logarithmic differentials produces a canonical $C$-linear homomorphism*
$$\mathrm{ev}_v : E_v^0 \longrightarrow H^0(C_v^\bullet) = \begin{cases} C/(\pi f'(\pi))\,d\log\pi & (\epsilon_v = 1), \\ C/(f'(\pi))\,d\pi & (\epsilon_v = 0). \end{cases}$$

*(b) **(Good log chart independence, including $p \mid n$ and wild places)** Let $W' = W(\kappa') \supseteq W$ be a finite unramified extension splitting the branches of $\mathcal{D}$ at $x_0$, and $C' = C \otimes_W W'$ (a single DVR, finite étale over $C$ with uniformizer $\pi$ and Eisenstein equation $f(T)$). On any good étale log chart $(U_{\mathrm{et}}, t_1, \dots, t_r, z_{r+1}, \dots, z_a)$ over $W'$ around a lift of $x_0$ (with $\mathcal{D}|_{U_{\mathrm{et}}} = \{t_1 \cdots t_r = 0\}$ and $t_i(P) = \pi^{n_i} u_i$, $z_j(P) = Z_j(\pi)$), $\mathrm{ev}_v \otimes_C C'$ is given on the basis $\frac{dt_i}{t_i}, dz_j$ by*
$$\mathrm{ev}_v\!\left(\frac{dt_i}{t_i}\right) = \left(n_i + \pi \frac{U_i'(\pi)}{u_i}\right) d\log\pi, \qquad \mathrm{ev}_v(dz_j) = \pi Z_j'(\pi)\,d\log\pi \qquad (\epsilon_v = 1),$$
*and $\mathrm{ev}_v(dz_j) = Z_j'(\pi)\,d\pi$ ($\epsilon_v = 0$). Replacing $(t_i, z_j)$ by any other good log chart $(\tilde{t}_i, \tilde{z}_j)$ over $W'$ preserves $\mathrm{ev}_v(\omega)$ **element-by-element** in $H^0(C_v^{\prime\bullet})$ for every $\omega \in E_v^0 \otimes_C C'$, including when $p \mid n_i$ or $p \mid e_v$.*

*(c) **(Specialization to log curves $a = 1$)** When $\dim X = 1$, $\mathcal{D}/B_0$ is finite étale with no crossings ($r \le 1$). At any contact $x_0 \in \mathcal{D}$, any Zariski-local defining equation $h \in \mathcal{O}_{\mathcal{X}, x_0}$ of $\mathcal{D}$ has $dh$ a generator of $\Omega^1_{\mathcal{X}/B_0, x_0}$, so $dh/h$ already forms a Zariski-local basis of $\Omega^1_{\mathcal{X}/B_0}(\log \mathcal{D})_{x_0}$ over $B_0$ without étale splitting; after any unramified splitting $W'/W$, $\mathrm{ev}_v(dh/h)$ agrees element-by-element with the split branch evaluation via faithful flatness.*

*(d) **(Integral lift and lattice-basis independence)** For any presentation $\omega = \sum_\alpha c_\alpha \mathcal{P}^*(\tilde{\omega}_\alpha) \in E_v^0$ with $c_\alpha \in C$ and local sections $\tilde{\omega}_\alpha \in \Omega^1_{\mathcal{X}/B_0}(\log \mathcal{D})(U_{\mathrm{et}})$, $\mathrm{ev}_v(\omega)$ depends only on $\omega \in E_v^0$ (equivalently on its generic fiber image in $E_{F_v}$), not on the choice of local lifts $\tilde{\omega}_\alpha$ or $C$-presentation. Changing the $C$-basis of the saturated lattice $U_v^0$ by any $M \in \mathrm{GL}_{\dim U}(C)$ leaves $\mathrm{ev}_v(U_v^0)$, its length $\ell_v := \ell_C(\mathrm{ev}_v(U_v^0))$, and $\rho_v(U_v^0)$ unchanged.*

*(e) **(Exact compatibility with `IR58 (1)` and `IR58 §6`)** At a contact ($\epsilon_v = 1$), $\operatorname{Res}_v \circ \mathrm{ev}_v : E_v^0 \to \kappa_v$ equals the `IR58 (1)` residue functional $\rho_v = \sum_{i=1}^r n_i \operatorname{res}_i$ (with $n_i$ reduced mod $p$), including when $p \mid n_i$ or $p \mid e_v$. Hence $b_v := \ell_C(U_v^0 / (U_v^0 \cap E_v^\rho)) = \dim_{\kappa_v} \rho_v(U_v^0) \in \{0, 1\}$.*

*(f) **(Sharp local length bounds, `Bridge.md:7`)** For every $v \notin S_F$,*
$$b_v = 1 \implies \ell_v = d_v + 1 \ge e_v; \qquad b_v = 0 \implies 0 \le \ell_v \le d_v.$$
*In particular, $b_v \le \ell_v \le d_v + b_v$ holds everywhere outside $S_F$, and all values $0 \le \ell_v \le d_v$ are attainable when $b_v = 0$ (including $\ell_v = d_v$ at contacts where $p \mid n$ or where branch residues cancel).*

### Proof of Theorem 1

**(a) Existence.** Since $\mathcal{X}/B_0$ is proper, the valuative criterion of properness gives a unique $B_0$-morphism $\mathcal{P} : \operatorname{Spec} C \to \mathcal{X}$ extending $P : \operatorname{Spec} F_v \to X$. Equip $\mathcal{X}$ with the divisorial log structure $\mathcal{M}_{\mathcal{X}}(U) = \mathcal{O}_U \cap \mathcal{O}_{U \setminus \mathcal{D}_U}^\times$. Because $P \in (X \setminus D)(F)$, the generic point $\operatorname{Spec} F_v$ maps into $\mathcal{X} \setminus \mathcal{D}$. Therefore, for every étale neighborhood $U \to \mathcal{X}$ of $x_0 = \mathcal{P}(\mathfrak{m}_v)$ and every $t \in \mathcal{M}_{\mathcal{X}}(U)$, $\mathcal{P}^*(t) \in C$ is invertible in $F_v$, hence lies in $C \setminus \{0\} = \mathcal{M}_C^{\mathrm{log}}$. If $\epsilon_v = 0$ ($x_0 \notin \mathcal{D}$), then $t$ is already invertible at $x_0$, so $\mathcal{P}^*(t) \in C^\times = \mathcal{M}_C^{\mathrm{triv}}$. Thus $\mathcal{P}$ is canonically a morphism of log schemes $(\operatorname{Spec} C, \mathcal{M}_C) \to (\mathcal{X}, \mathcal{M}_{\mathcal{X}})$ over $(\operatorname{Spec} B_0, B_0^\times)$. Since $(\mathcal{X}, \mathcal{D})/B_0$ is smooth with relative normal crossings, Kato's log differential sheaf $\Omega^1_{(\mathcal{X}, \mathcal{M}_{\mathcal{X}})/(B_0, B_0^\times)}$ is canonically identified with $\Omega^1_{\mathcal{X}/B_0}(\log \mathcal{D})$. Pulling back log differentials along $\mathcal{P}$ and applying Lemma 2.1 yields the canonical $C$-linear map $\mathrm{ev}_v : \mathcal{P}^* \Omega^1_{\mathcal{X}/B_0}(\log \mathcal{D}) \to H^0(C_v^\bullet)$.

**(b) Good log chart independence.** Choose a finite extension $\kappa'/\kappa_v$ splitting the geometric branches of $\mathcal{D}$ at $x_0$ and the residue fiber of an étale chart $U_{\mathrm{et}} \to \mathcal{X}_{W'}$, where $W' = W(\kappa') \supseteq W$. Then $C' := C \otimes_W W'$ is a single DVR, finite étale (hence faithfully flat) over $C$, with the same uniformizer $\pi$, Eisenstein polynomial $f(T) \in W[T] \subset W'[T]$, and different exponent $d_v$. By Hensel's lemma on the étale map $U_{\mathrm{et}} \to \mathcal{X}_{W'}$, $\mathcal{P}_{C'}$ lifts uniquely (for a chosen residue lift) to $\tilde{\mathcal{P}} : \operatorname{Spec} C' \to U_{\mathrm{et}}$.

Let $(t_1, \dots, t_r, z_{r+1}, \dots, z_a)$ and $(\tilde{t}_1, \dots, \tilde{t}_r, \tilde{z}_{r+1}, \dots, \tilde{z}_a)$ be two good étale log charts on $U_{\mathrm{et}}/W'$ with $\mathcal{D}|_{U_{\mathrm{et}}} = \{t_1 \cdots t_r = 0\} = \{\tilde{t}_1 \cdots \tilde{t}_r = 0\}$. After permuting indices and shrinking $U_{\mathrm{et}}$, $\tilde{t}_i = v_i t_i$ with $v_i \in \mathcal{O}(U_{\mathrm{et}})^\times$ ($1 \le i \le r$). Since $U_{\mathrm{et}} \to \mathbb{A}^a_{W'}$ is étale, every $h \in \mathcal{O}(U_{\mathrm{et}})$ satisfies
$$dh = \sum_{k=1}^r \frac{\partial h}{\partial t_k}\,dt_k + \sum_{l=r+1}^a \frac{\partial h}{\partial z_l}\,dz_l \quad \text{in } \Omega^1_{U_{\mathrm{et}}/W'}.$$
Because $\mathrm{ev}_v$ is a $W'$-derivation into $H^0(C_v^{\prime\bullet})$ satisfying $d(t_k(P)) = t_k(P)\,d\log(t_k(P))$, applying $\tilde{\mathcal{P}}^*$ to the identity above yields
$$d(h(P)) = \sum_{k=1}^r \left(t_k \frac{\partial h}{\partial t_k}\right)(P) d\log(t_k(P)) + \sum_{l=r+1}^a \frac{\partial h}{\partial z_l}(P) d(z_l(P)) \quad \text{in } H^0(C_v^{\prime\bullet}).$$
Applying this to $h = v_i$ and dividing by $v_i(P) \in C'^\times$, we obtain
$$d\log(\tilde{t}_i(P)) = d\log(t_i(P)) + \frac{d(v_i(P))}{v_i(P)} = \mathrm{ev}_v\!\left(\frac{dt_i}{t_i} + \frac{dv_i}{v_i}\right),$$
and applying it to $h = \tilde{z}_j$ gives $d(\tilde{z}_j(P)) = \mathrm{ev}_v(d\tilde{z}_j)$. Since the transition matrix between $(\frac{dt_i}{t_i}, dz_j)$ and $(\frac{d\tilde{t}_i}{\tilde{t}_i}, d\tilde{z}_j)$ lies in $\mathrm{GL}_a(\mathcal{O}(U_{\mathrm{et}}))$, the explicit evaluation formulas agree element-by-element on every $\omega \in E_v^0 \otimes_C C'$, with zero assumptions on $p \nmid n_i$ or $p \nmid e_v$. When $\epsilon_v = 0$, $r = 0$ and the same identity holds in $H^0(C_v^{\prime\bullet})^{\mathrm{ord}} = C'/(f'(\pi))\,d\pi$.

**(c) Curves ($a = 1$).** On a smooth curve $\mathcal{X}/B_0$, a relative normal crossings divisor $\mathcal{D}/B_0$ is finite étale. At $x_0 \in \mathcal{D}$, $\mathcal{D}$ is Zariski-locally cut out by a single element $h \in \mathcal{O}_{\mathcal{X}, x_0}$ whose differential $dh$ generates $\Omega^1_{\mathcal{X}/B_0, x_0}$ (by étaleness of $\mathcal{D} \to \operatorname{Spec} B_0$). Hence $\frac{dh}{h}$ already generates $\Omega^1_{\mathcal{X}/B_0}(\log \mathcal{D})_{x_0}$ Zariski-locally. Over an unramified splitting $W'/W$ where $h = v \cdot t_1$ with $v \in \mathcal{O}_{U_{\mathrm{et}}}^\times$, part (b) gives $\mathrm{ev}_v(dh/h) = \mathrm{ev}_v(dt_1/t_1) + \mathrm{ev}_v(dv/v)$, and faithful flatness of $C \to C'$ gives $\ell_{C'}(\mathrm{im}(\mathrm{ev}_v \otimes_C C')) = \ell_C(\mathrm{im}(\mathrm{ev}_v)) = \ell_v$.

**(d) Integral lifts and lattice representatives.** By construction, $\mathrm{ev}_v$ is a $C$-module homomorphism defined directly on the fiber $E_v^0 = \Omega^1_{\mathcal{X}/B_0}(\log \mathcal{D})_{x_0} \otimes_{\mathcal{O}_{\mathcal{X}, x_0}} C$. If two local sections $\tilde{\omega}_1, \tilde{\omega}_2 \in \Omega^1_{\mathcal{X}/B_0}(\log \mathcal{D})(U_{\mathrm{et}})$ agree in $E_v^0$ — equivalently, agree at the generic fiber $P \in X(F_v)$, because $E_v^0$ is free over $C$ and hence embeds into $E_{F_v} = E_v^0 \otimes_C F_v$ — then their difference $\sum g_i \omega_i$ has $\mathcal{P}^*(g_i) = 0$ in $C'$, so $\mathrm{ev}_v(\tilde{\omega}_1 - \tilde{\omega}_2) = \sum \mathcal{P}^*(g_i)\mathrm{ev}_v(\omega_i) = 0$. Likewise, any two $C$-linear presentations of $\omega \in E_v^0$ evaluate identically (even when $\mathcal{P}^* : \mathcal{O}_{\mathcal{X}, x_0} \to C$ is non-surjective). For any $M \in \mathrm{GL}_s(C)$ acting on a $C$-basis of $U_v^0$, the $C$-submodule $\mathrm{ev}_v(U_v^0) \subseteq H^0(C_v^\bullet)$ and the $\kappa_v$-subspace $\rho_v(U_v^0) \subseteq \kappa_v$ depend only on the $C$-module $U_v^0$, not on its basis.

**(e) Compatibility with `IR58 (1)`.** At $\epsilon_v = 1$, reducing the coordinate formulas of (b) modulo $\pi$ kills both $\pi U_i'(\pi)/u_i$ and $\pi Z_j'(\pi)$ and maps $n_i \mapsto n_i \bmod p \in \kappa'$, giving
$$\operatorname{Res}_v(\mathrm{ev}_v(\omega)) = \sum_{i=1}^r (c_i \bmod \pi)\cdot (n_i \bmod p) = \rho_v(\omega) \in \kappa'.$$
Because $C'/C$ is faithfully flat (and $\kappa'/\kappa_v$ is a field extension), $\rho_v(U_v^0) \neq 0 \iff (\rho_v \otimes_{\kappa_v} \kappa')(U_v^0 \otimes_C C') \neq 0$. Since $\kappa_v$ has $C$-length $1$ and $E_v^\rho = \ker \rho_v$ (`IR58:29-30`), the `IR58 (2)` local charge for $F$-rational $U$ (`IR58:38-41,61`) is
$$\ell_C\!\left(\frac{U_v^0}{U_v^0 \cap E_v^\rho}\right) = \ell_C(\rho_v(U_v^0)) = \dim_{\kappa_v} \rho_v(U_v^0) = b_v \in \{0, 1\}.$$

**(f) Sharp local length bounds.**
- **Case $b_v = 1$** (necessarily $\epsilon_v = 1$ since $\rho_v = 0$ off contacts, `IR58:33`). There exists $\omega \in U_v^0$ with $\operatorname{Res}_v(\mathrm{ev}_v(\omega)) = \rho_v(\omega) \neq 0$, so the coefficient of $d\log\pi$ in $\mathrm{ev}_v(\omega)$ is a unit in $C^\times$. Since $H^0(C_v^\bullet)^{\mathrm{log}} \cong C/(\pi^{d_v + 1})$ is cyclic over $C$, $\mathrm{ev}_v(U_v^0) = H^0(C_v^\bullet)^{\mathrm{log}}$ is the **entire** target, whence $\ell_v = d_v + 1$. By Dedekind's different inequality for finite separable extensions of $p$-adic fields (whose residue extensions are finite, hence separable), $d_v \ge e_v - 1$ (strict iff $p \mid e_v$). Therefore $\ell_v = d_v + 1 \ge e_v$.
- **Case $b_v = 0$, $\epsilon_v = 1$.** Every $\omega \in U_v^0$ satisfies $\operatorname{Res}_v(\mathrm{ev}_v(\omega)) = 0$, so $\mathrm{ev}_v(U_v^0) \subseteq \pi H^0(C_v^\bullet)^{\mathrm{log}} \cong \pi C/(\pi^{d_v + 1})$, which has length $(d_v + 1) - 1 = d_v$. Hence $0 \le \ell_v \le d_v = d_v + b_v$. Sharpness: on $(\mathbb{P}^1_{\mathbb{Z}_p}, \{0,1,\infty\})$ at a trait with $d_v \ge 2$ and $x(P) = \pi^p (1 + \pi)$, $n = p$ gives $b_v = 0$, while $p + \pi/(1+\pi)$ has valuation $1$ (since $v_\pi(p) = e_v \ge 2$), attaining $\ell_v = d_v$; at $x(P) = \pi^p$ with $d_v = e_v - 1$ (tame), $v_\pi(p) = e_v = d_v + 1$ attains $\ell_v = 0$.
- **Case $b_v = 0$, $\epsilon_v = 0$.** The ordinary target $H^0(C_v^\bullet)^{\mathrm{ord}} \cong C/(\pi^{d_v})$ has length $d_v$, so $0 \le \ell_v \le d_v = d_v + b_v$. $\square$

*(Exact arithmetic check: `Charge.py` Suite 2 runs 215 exact checks across $(\mathbb{P}^1, \{0,1,\infty\})$, the elliptic log curve $E: y^2 = x^3 + x + 1$ away from $\{2, 31\}$ with split boundary $\{x=0\}$, unsplit étale boundary $\{x=1\}$ over $W(\mathbb{F}_{25})$, non-contact chart changes $x \leftrightarrow y$, proper-subfield point lift over $\mathbb{Z}_2[\sqrt{2}]$, and the 2D crossing $(\mathbb{P}^1 \times \mathbb{P}^1, \{t_1 t_2 = 0\})$ with residue cancellation on $U = \operatorname{span}(\frac{dt_1}{t_1} - \frac{dt_2}{t_2})$ attaining $b_v(U) = 0, \ell_v(U) = d_v > 0$.)*

---

## 4. Theorem 2: Exact Tower Functoriality and the `IR47:111-115` Principal Unit Factor

`Bridge.md:3` instructs: "For the trace construction extend the evaluated image by the differential tower injection. For the residue construction use the original point-field lattice." We verify that this tower injection agrees with model evaluation upstairs and clarify `IR47:108-115`.

**Theorem 2 (Tower compatibility and exact `IR47 §3` transition).** *Under the hypotheses of Theorem 1, let $L/F$ be a finite extension, $w \mid v$ a place of $L$ with ring of integers $B = \mathcal{O}_{L,w}$, relative ramification index $r = e_{w/v}$, relative different exponent $d_{w/v}$, and $\mathcal{P}_B : \operatorname{Spec} B \to \operatorname{Spec} C \xrightarrow{\mathcal{P}} \mathcal{X}$. Then:*
1. *The contact mark is unchanged ($\epsilon_w = \epsilon_v$), saturation commutes with flat base change ($U_w^0 = U_v^0 \otimes_C B$), and the diagram*
   $$\begin{array}{ccc}
   E_v^0 \otimes_C B & \xrightarrow{\;\sim\;} & E_w^0 \\
   \downarrow \mathrm{ev}_v \otimes_C B & & \downarrow \mathrm{ev}_w \\
   H^0(C_v^\bullet) \otimes_C B & \hookrightarrow & H^0(C_w^\bullet)
   \end{array}$$
   *commutes, with bottom map injective of cokernel length $d_{w/v} - (r - 1)\epsilon_v$.*
2. *In the marked case ($\epsilon_v = 1$), writing the totally ramified part over $C_{\mathrm{ur}}$ by Eisenstein equation $g(X) = X^r + \pi_v h(X) = 0$ with $h(X) = \sum_{j=0}^{r-1} c_j X^j$, $c_j = C_j(\pi_v) \in C_{\mathrm{ur}}$, the exact image of $d\log\pi_v$ in $H^0(C_w^\bullet)$ satisfies*
   $$u_{\mathrm{left}} \cdot d\log\pi_v = \pi_w^{1-r} g'(\pi_w)\, d\log\pi_w \pmod{\pi_w f_w'(\pi_w)}, \qquad u_{\mathrm{left}} := 1 + \frac{\pi_v \sum_{j=0}^{r-1} \pi_w^j C_j'(\pi_v)}{h(\pi_w)} \in 1 + \pi_v B \subset B^\times.$$
3. *Consequently, the evaluated image $J_w := \mathrm{ev}_w(U_w^0)$ coincides with the tower-injected image $\mathrm{im}(J_v \otimes_C B \hookrightarrow H^0(C_w^\bullet))$ and has exact $B$-length $\ell_w = r \ell_v$, satisfying the fixed pulled-back coordinate hypothesis of `Global.md:3` and `Minimum.md:19`.*

*Proof.* Commutativity of the diagram is immediate from functoriality of Kato logarithmic differentials applied to $(\operatorname{Spec} B, \mathcal{M}_B) \to (\operatorname{Spec} C, \mathcal{M}_C) \to (\mathcal{X}, \mathcal{M}_{\mathcal{X}})$, since $\mathcal{P}_B(\mathfrak{m}_w)$ lies over $x_0 = \mathcal{P}(\mathfrak{m}_v)$ (preserving $\epsilon_w = \epsilon_v$) and $E_v^0/U_v^0$ is free over the DVR $C$ (preserving saturation under $-\otimes_C B$). For (2), passing to $C_{\mathrm{ur}}$ leaves $\pi_v$ a uniformizer with zero relative different. Differentiating $\pi_v = -\pi_w^r / h(\pi_w)$ in the **absolute** module $H^0(C_w^\bullet)$ over $W_w$ gives
$$d(h(\pi_w)) = \pi_w h'(\pi_w)\,d\log\pi_w + \left(\sum_{j=0}^{r-1} \pi_w^j \pi_v C_j'(\pi_v)\right) d\log\pi_v,$$
hence $u_{\mathrm{left}} d\log\pi_v = \left(r - \frac{\pi_w h'(\pi_w)}{h(\pi_w)}\right) d\log\pi_w = \pi_w^{1-r} g'(\pi_w)\,d\log\pi_w$ (using $g'(\pi_w) = r\pi_w^{r-1} + \pi_v h'(\pi_w) = \pi_w^{r-1}(r - \pi_w h'(\pi_w)/h(\pi_w))$). Note that in the relative quotient $C_{w/v}$ (`IR47:108-115`), $d\log\pi_v = 0$ already kills the $C_j'(\pi_v)$ sum, giving cokernel length $v_{\pi_w}(\pi_w^{1-r} g'(\pi_w)) = d_{w/v} - r + 1$. Since $u_{\mathrm{left}} \in 1 + \pi_v B$ is a unit and $\ell_B(H^0(C_v^\bullet)\otimes_C B) + \ell_B(C_{w/v}) = r(d_v + \epsilon_v) + (d_{w/v} - (r-1)\epsilon_v) = d_w + \epsilon_v = \ell_B(H^0(C_w^\bullet))$ by transitivity of the different ($d_w = r d_v + d_{w/v}$), the left map is injective. Finally, since $B/C$ has ramification index $r$, tensoring a cyclic $C$-module $C/(\pi_v^{\ell_v})$ with $B$ gives $B/(\pi_w^{r\ell_v})$ of $B$-length $\ell_w = r\ell_v$. $\square$

*(Exact arithmetic check: `Charge.py` Suite 3a verifies this on the wild-over-wild extension $C = \mathbb{Z}_2[\pi_v]/(\pi_v^2 - 2)$ ($d_v = 3$) to $B = C[\pi_w]/(\pi_w^2 + \pi_v(1+\pi_v))$ ($f_B(T) = T^4 + 4T^2 + 2$, $d_w = 11$, $d_{w/v} = 5$, colength $4$), confirming $u_{\mathrm{left}} \cdot d\log\pi_v \equiv 2\,d\log\pi_w \pmod{\pi_w^{12}}$ while $d\log\pi_v \not\equiv 2\,d\log\pi_w \pmod{\pi_w^{12}}$ without $u_{\mathrm{left}}$, plus exact $\ell_w = 2\ell_v$ and the tame-over-wild zero-colength case $T^6 - 2$.)*

---

## 5. Theorem 3: Global Inequalities of `Bridge.md:11-20`

Under the hypotheses of Theorem 1, put $d := [F:\mathbb{Q}]$, fix arbitrary layer integers $k_v \ge 1$ for $v \notin S_F$, and define (matching `Bridge.md:11`, `IR58:38-41`, `IR47:12`, `Global.md:7`, `Minimum.md:7-9`):
$$R := \mathcal{R}_1(P, U; F) = \frac{1}{d}\sum_{v \notin S_F} b_v \log Nv, \qquad \delta := \delta_F = \frac{1}{d}\sum_{v \text{ finite}} d_v \log Nv,$$
$$D := \frac{1}{d}\sum_{v \notin S_F} \ell_v \log Nv, \qquad Z_{\mathrm{alg}} := \frac{1}{d}\sum_{v \notin S_F} e_v G_{p_v, k_v}\!\left(\frac{\ell_v}{e_v}\right) \log Nv,$$
where for prime $p$, $k \ge 1$, and $x \ge 0$,
$$G_{p,k}(x) := x - \frac{\min(x, 1)}{p - 1} + \sum_{j=1}^k w_j \min\!\left(p^{-j},\, \max(0, x - s_j)\right), \quad s_j := 1 - \sum_{a=1}^j p^{-a}, \quad w_j := \begin{cases} p^{-j} & (j < k), \\ \frac{1}{p^{k-1}(p-1)} & (j = k). \end{cases}$$

**Lemma 5.1 (Exact properties of $G_{p,k}$, unconditionally from `Minimum.md:7-9`).** *For every prime $p$ and $k \ge 1$:*
1. *$G_{p,k}(0) = 0$, and $G_{p,k}$ is continuous, piecewise linear, convex, weakly increasing, and $1$-Lipschitz on $[0, \infty)$, with slopes $\frac{p-2}{p-1}$ on $(0, s_k)$, $\frac{p-2}{p-1} + w_j \in [0, 1]$ on $(s_j, s_{j-1})$ ($j = k, \dots, 1$, weakly increasing from left to right since $w_k \le w_{k-1} < \cdots < w_1 < \frac{1}{p-1}$), and $1$ on $(1, \infty)$.*
2. *$0 \le G_{p,k}(x) \le x$ for all $x \ge 0$.*
3. *For all $x \ge 1$,*
   $$G_{p,k}(x) = x - \frac{p(1 - p^{-2k})}{p^2 - 1} = x - \frac{1}{p - 1} + \frac{1 + p^{1 - 2k}}{p^2 - 1} > x - \frac{1}{p - 1}.$$
   *In particular, $G_{2,k}(1) = \frac{1 + 2^{1-2k}}{3} > \frac{1}{3}$, and for every $p \ge 3$ and $e \ge 2$,*
   $$e\,G_{p,k}(1) > e\!\left(1 - \frac{1}{p - 1}\right) \ge \frac{2(p - 2)}{p - 1} = 1 + \frac{p - 3}{p - 1} \ge 1.$$

*Proof.* On $(s_j, s_{j-1})$ ($s_0 = 1$, $s_{j-1} - s_j = p^{-j}$), terms with $c < j$ vanish, the $c = j$ term is $w_j(x - s_j)$, and terms with $c > j$ saturate at $w_c p^{-c}$ (since $s_j - s_c = \sum_{a=j+1}^c p^{-a} \ge p^{-c}$). Hence $G'_{p,k}(x) = 1 - \frac{1}{p-1} + w_j = \frac{p-2}{p-1} + w_j$. Since $w_k = \frac{1}{p^{k-1}(p-1)} \le p^{-(k-1)} = w_{k-1} < \cdots < p^{-1} < \frac{1}{p-1}$ (with $w_k = w_{k-1}$ iff $p = 2, k \ge 2$, and $w_k = \frac{1}{p-1}$ iff $k = 1$), every slope lies in $[0, 1]$ and increases weakly from left to right. Integrating from $G_{p,k}(0) = 0$ gives (1) and (2). For $x \ge 1$, every $H_j(x) = p^{-j}$, so
$$\sum_{j=1}^k w_j p^{-j} = \sum_{j=1}^{k-1} p^{-2j} + \frac{p^{1-2k}}{p - 1} = \frac{1 - p^{2-2k}}{p^2 - 1} + \frac{p^{2-2k} + p^{1-2k}}{p^2 - 1} = \frac{1 + p^{1-2k}}{p^2 - 1},$$
and $\frac{1}{p-1} - \frac{1 + p^{1-2k}}{p^2 - 1} = \frac{p(1 - p^{-2k})}{p^2 - 1}$, proving (3). $\square$

**Theorem 3 (Global Charge–Trace Comparison, `Bridge.md:11-20`).** *Under the hypotheses of Theorem 1:*
1. *The sums defining $R, D, Z_{\mathrm{alg}}$ have finite support.*
2. *Unconditionally (using none of `IR58 (S)` and none of the archimedean metrics),*
   $$R \le D \le R + \delta, \qquad Z_{\mathrm{alg}} \le D, \qquad R - \sum_{b_v = 1} \frac{\log Nv}{(p_v - 1)[F:\mathbb{Q}]} \le Z_{\mathrm{alg}},$$
   *and for every $\eta > 0$,*
   $$(1 - \eta) R - \sum_{p < 1 + 1/\eta} \frac{\log p}{p - 1} \le Z_{\mathrm{alg}} \le R + \delta.$$
   *In fact, writing $R = \sum_p R_p \log p$, $D = \sum_p D_p \log p$, $Z_{\mathrm{alg}} = \sum_p Z_p \log p$, $\delta = \sum_p \delta_p \log p$, every inequality above holds prime-by-prime in $\mathbb{Q}$. Moreover, the lower bound sharpens to*
   $$R - \frac{2}{3}\sum_{\substack{b_v = 1 \\ p_v = 2}} \frac{\log Nv}{d} - \sum_{\substack{b_v = 1 \\ p_v \ge 3,\; e_v = 1}} \frac{p_v \log Nv}{(p_v^2 - 1)d} \le Z_{\mathrm{alg}}.$$
3. *Conditional on `Global.md:3-9` and `Minimum.md:3-36` (which depend on `HQ1`, `IR55 §4.2`, `IR56 §6.1`, and `Visibility.md`), $Z_{\mathrm{alg}}$ equals the minimum finite trace degree $Z$ over finite extensions $L/F$ with tower-injected images, so (2) holds with $Z$ in place of $Z_{\mathrm{alg}}$.*

*Proof.* (1) Off contacts and off primes ramified in $F/\mathbb{Q}$, $b_v = 0$ and $d_v = 0$, so Theorem 1(f) gives $\ell_v = 0$. Both contacts of $P \in (X \setminus D)(F)$ and ramified primes of $F/\mathbb{Q}$ are finite sets.

(2) Fix a rational prime $p$. Multiply $b_v \le \ell_v \le d_v + b_v$ (Theorem 1(f)) by $f_v / d > 0$ and sum over $v \mid p, v \notin S_F$: since $d_v \ge 0$ at any $v \in S_F$,
$$R_p = \frac{1}{d}\sum_{\substack{v \mid p \\ v \notin S_F}} b_v f_v \le \frac{1}{d}\sum_{\substack{v \mid p \\ v \notin S_F}} \ell_v f_v = D_p \le R_p + \frac{1}{d}\sum_{\substack{v \mid p \\ v \notin S_F}} d_v f_v \le R_p + \delta_p.$$
By Lemma 5.1(2), $e_v G_{p, k_v}(\ell_v / e_v) \le e_v (\ell_v / e_v) = \ell_v$, giving $Z_p \le D_p$.

For the lower bound on $Z_p$, inspect each $v \mid p, v \notin S_F$:
- If $b_v = 0$: $e_v G_{p, k_v}(\ell_v / e_v) \ge 0 = b_v(1 - \frac{1}{p-1})$.
- If $b_v = 1$: Theorem 1(f) gives $\ell_v = d_v + 1 \ge e_v$, so $\ell_v / e_v \ge 1$. By monotonicity and Lemma 5.1(3), $e_v G_{p, k_v}(\ell_v / e_v) \ge e_v G_{p, k_v}(1)$.
  - At $p = 2$: $e_v G_{2, k_v}(1) > \frac{1}{3} > 0 = 1 - \frac{1}{2-1}$ (losing $< \frac{2}{3}$ per unit of $b_v$).
  - At $p \ge 3, e_v = 1$: $G_{p, k_v}(1) = 1 - \frac{p(1 - p^{-2k_v})}{p^2 - 1} > 1 - \frac{p}{p^2 - 1} > 1 - \frac{1}{p - 1}$.
  - At $p \ge 3, e_v \ge 2$: $e_v G_{p, k_v}(1) > \frac{2(p-2)}{p-1} \ge 1 > 1 - \frac{1}{p - 1}$ (zero loss relative to $b_v$!).

Weighting by $f_v / d$ and summing over $v \mid p, v \notin S_F$ yields both $R_p - \frac{1}{p-1} R_p \le Z_p$ and the sharpened inequality.

For any $\eta > 0$:
- If $p \ge 1 + 1/\eta$, then $\frac{1}{p - 1} \le \eta$, so $(1 - \eta) R_p \le (1 - \frac{1}{p-1}) R_p \le Z_p$.
- If $p < 1 + 1/\eta$, then $R_p = \frac{1}{d}\sum_{v \mid p, v \notin S_F} b_v f_v \le \frac{1}{d}\sum_{v \mid p} e_v f_v = 1$, whence $\frac{R_p}{p - 1} \le \frac{1}{p - 1}$ and therefore $(1 - \eta) R_p - \frac{1}{p - 1} \le R_p - \frac{R_p}{p - 1} \le Z_p$.

Multiplying each prime inequality by $\log p > 0$ and summing over $p$ gives all four displayed estimates in `Bridge.md:13-14,18`. The constant $\sum_{p < 1 + 1/\eta} \frac{\log p}{p - 1}$ depends solely on $\eta$, independent of $[F:\mathbb{Q}]$, $U$, and $(k_v)$.

(3) Theorem 2 verifies the fixed pulled-back coordinate hypothesis (`Global.md:3`), and (1) verifies finite support (`Global.md:3`), so `Global.md:5-9` identifies $Z = Z_{\mathrm{alg}}$ conditional on `Minimum.md`. $\square$

*(Exact arithmetic check: `Charge.py` Suite 3b–3c runs 520 exact checks covering $G_{p,k}$ identities/convexity/1-Lipschitz/refinement bounds across $p \in \{2,3,5,7,11,13\}$, $1 \le k \le 7$, $1 \le e \le 10$, plus four global multi-place number fields — including the explicit global points $x(P) = 270/319 \in \mathbb{P}^1(\mathbb{Q})$, $x(P) = 2(1+\sqrt{2}) \in \mathbb{P}^1(\mathbb{Q}(\sqrt{2}))$ achieving exact equality $D = R + \delta = \frac{3}{2}\log 2 + \frac{1}{2}\log 7$ with $Z_2 = 7/8, Z_7 = 3/7$, $x(P) = 3\sqrt{2} \in \mathbb{P}^1(\mathbb{Q}(\sqrt{2}))$, and the genuine degree-6 splitting of $\mathbb{Q}(\sqrt[3]{2}, \sqrt{5})$ with $\operatorname{disc} = 2^4 \cdot 3^6 \cdot 5^3$ — verified via exact `Fraction` prime-by-prime bounds and certified exact rational interval arithmetic for mixed-sign $\log p$ combinations across 9 values of $\eta$.)*

---

## 6. Exact Boundary of Hypotheses: Explicit Failure Counterexamples (NC-1 to NC-6)

Every hypothesis in Theorems 1–3 is necessary. Dropping any single condition yields an explicit failure counterexample, each reproduced with exact assertions in `Charge.py` Suite 4:

| Control | Dropped Hypothesis | Explicit Counterexample | Observed Failure |
|---|---|---|---|
| **NC-1** | (H2) Unramified base $B_0$ (`Bridge.md:3`, `IR58:26`) | $k = F = \mathbb{Q}(\sqrt{2})$, $v = (\sqrt{2})$, $B_0 = \mathbb{Z}_2[\sqrt{2}]$, $X = \mathbb{P}^1_{B_0}$, $D = \{0, \infty\}$, $P = 1 + \sqrt{2}$ (non-contact). Charts $x$ and $y = x/(1+\sqrt{2})$ satisfy $dy/y = dx/x \in \Omega^1_{\mathcal{X}/B_0}(\log \mathcal{D})$. | Absolute IR47 evaluation gives $\ell_v(x) = 3$ vs $\ell_v(y) = 0$: **chart independence fails**. |
| **NC-2** | (H3) Relative normal crossings divisor (`IR58:26`) | $\mathcal{X} = \mathbb{P}^1_{\mathbb{Z}_5}$, colliding divisor $\mathcal{D} = \{x(x-5) = 0\} \cup \{\infty\}$, $F = \mathbb{Q}$, $x(P) = 10 = 2 \cdot 5$. Naive log generator $\omega = \frac{dx}{x(x-5)}$. | Evaluates to $\frac{1}{5} d\log 5 \notin \mathbb{Z}_5/(5)\,d\log 5$ ($v_5 = -1$): **evaluation existence fails**. |
| **NC-3** | (H3) Smooth proper curve reduction (`IR47:20-21`) | Nodal model $\mathcal{X}: xy = 5$ over $\mathbb{Z}_5$, $\mathcal{D} = \emptyset$ ($b_v = 0$), $C = \mathbb{Z}_5[\pi]/(\pi^2 - 5)$ ($d_v = 1$), $P = (\pi, \pi)$. Dualizing generator $\eta = dx/x = -dy/y$. | Evaluates to $d\pi/\pi \notin C/(f'(\pi))\,d\pi$ (non-integral in unmarked target); even in marked target gives $\ell_v = 2 > 1 = d_v + b_v$: **both existence and $\ell_v \le d_v + b_v$ fail**. |
| **NC-4** | (H4) Saturated model lattice (`Bridge.md:3,5`) | $(\mathbb{P}^1_{\mathbb{Z}_5}, \{0,1,\infty\})$, $F = \mathbb{Q}$ ($d_5 = 0$), $x(P) = 5$ ($b_5 = 1$). Replace $E_5^0$ by non-saturated $\Lambda = 5 E_5^0$, or by enlarged $\Lambda' = 5^{-1} E_5^0$. | $\ell_5(\Lambda) = 0 < 1 = b_5$ (**$b_v \le \ell_v$ fails**); $\Lambda'$ has pole $1/5$ (**evaluation existence fails**). |
| **NC-5** | `IR58` charge $R$ vs `IR47` raw contact count $N^{(1)}$ (`Bridge.md:5,11`) | $(\mathbb{P}^1_{\mathbb{Z}_5}, \{0,1,\infty\})$, $F = \mathbb{Q}$ ($d_5 = 0$), $x(P) = 5^5$ ($n = 5 = p$). | Raw contact count $R_{\mathrm{IR47}, 5} = 1$, while $b_5 = 0$ and $\ell_5 = 0$ ($D_5 = 0$): **$R_{\mathrm{IR47}} \le D$ fails** ($1 \not\le 0$). |
| **NC-6** | Small-prime sum $\sum_{p < 1 + 1/\eta} \frac{\log p}{p-1}$ (`Bridge.md:18`) & $e_v = 1$ branch (`Bridge.md:16`) | $F = \mathbb{Q}$, $p = 2$, $k_2 = 1$, $b_2 = 1$, $\ell_2 = 1$, $e_2 = 1$, $\eta = 1/4$ (so $R_2 = 1$, $Z_2 = G_{2,1}(1) = 1/2$); also $p = 3, e = 1, k = 1$ ($G_{3,1}(1) = 2/3 < 1$). | $(1 - \eta) R_2 = 3/4 > 1/2 = Z_2$: **$(1-\eta)R \le Z$ fails without the finite-prime error sum**; restored once $\frac{1}{2-1} = 1$ is subtracted. |

---

## 7. Analysis Matrix of `rounds/083/Bridge.md`

| `Bridge.md` lines | Claim in `Bridge.md` | Cross-references | Audit Verdict & Notes |
|---|---|---|---|
| `Bridge.md:3` | Use `IR58 (1)-(3)` on good log charts with same omissions; evaluate saturated lattice of $F$-rational $U \subseteq E$ in `IR47` target using integral lifts of log forms over unramified base; require evaluation defined; marked at contacts, ordinary elsewhere; tower injection for trace, original lattice for residue. | `IR58:26-44,61,256-263`; `IR47:20-21,81-88,99-115`; `Global.md:3`; `Tower.md:3-9` | **Proved under (H1)–(H4)** (Theorems 1–2). Discharges the "require defined" assumption on smooth proper log models over unramified base, clarifies that $S$ must include non-model adelic changes of `IR58:26` (H4), and clarifies that "integral lifts" means $C$-linear combinations of local basis log forms when $\mathcal{P}^*$ is non-surjective. |
| `Bridge.md:5-7` | $b_v \in \{0,1\}$ is the `IR58` local charge of $U$; $b_v \le \ell_v \le d_v + b_v$. | `IR58:28-33,38-41,61`; `IR47:82-88`; `residue.py:52-61` | **Proved** (Theorem 1(e)–(f)), sharpened to $b_v = 1 \implies \ell_v = d_v + 1 \ge e_v$ and $b_v = 0 \implies 0 \le \ell_v \le d_v$. |
| `Bridge.md:9` | Target $C/(\pi f'(\pi))$ has length $d_v+1$; $d\log(\pi^n u)$ has coeff $n + \pi u'/u$; ordinary coeffs divisible by $\pi$; reduction mod $\pi$ is `IR58 (1)` even when $p \mid n$; $b_v=1$ fills target; $b_v=0$ lands in $\pi \cdot \text{target}$; ordinary target has length $d_v$; works after unramified chart splitting by faithful flatness. | `IR47:74,82-88`; `IR58:28-33,256-260`; `Quotient.md:25-29` | **Proved** (Lemma 2.1, Theorem 1(b)–(f)). Verified explicitly for uniformizer changes ($\lambda \equiv 1 \pmod{\pi}$), polynomial lifts ($U + fQ$), $p \mid n$, wild places, and unramified splitting over $W(\mathbb{F}_{p^2})$. |
| `Bridge.md:11-14` | $R \le D \le R + \delta$, $Z \le D$, $R - \sum_{b_v=1} \frac{\log Nv}{(p_v-1)[F:\mathbb{Q}]} \le Z$ for arbitrary $k_v \ge 1$. | `Global.md:5-9`; `Minimum.md:7-15`; `IR47:12`; `IR58:38-41` | **Proved unconditionally for $Z_{\mathrm{alg}}$** (Theorem 3(2)); identification $Z = Z_{\mathrm{alg}}$ is **conditional** on `Global.md` and `Minimum.md` (`HQ1`, `IR55 §4.2`, `IR56 §6.1`, `Visibility.md`). |
| `Bridge.md:16` | Active terms have $\ell_v \ge e_v$ by different inequality; $G(x) \ge x - 1/(p-1)$ for $x \ge 1$; $e_v \ge 2, p \ge 3 \implies e_v G(1) \ge 2(p-2)/(p-1) \ge 1$; $e_v=1 \implies G(1) \ge 1 - 1/(p-1)$; $p=2$ uses nonnegativity. | `Minimum.md:7-13`; `Global.md:13-15`; `check.py:29-36,60-68` | **Proved** (Lemma 5.1, Theorem 3(2)), with exact closed form $1 - G_{p,k}(1) = \frac{p(1 - p^{-2k})}{p^2 - 1}$ yielding strict inequalities and the sharper $p = 2$ bound $G_{2,k}(1) > 1/3$. |
| `Bridge.md:18-20` | $(1-\eta) R - \sum_{p < 1 + 1/\eta} \frac{\log p}{p-1} \le Z \le R + \delta$ for any $\eta > 0$; constants independent of $[F:\mathbb{Q}]$, $U$, $(k_v)$; no archimedean bound in `IR58 (3)`, no use of `(S)`, no recomputation over ramified extensions. | `IR58:14-16,44,57-59`; `Recompute.md:1-15`; `rounds/083/Status.md:5-6`; `rounds/088/Status.md:9` | **Proved** (Theorem 3(2)), including boundary values $1/\eta = p - 1$ and $\eta \ge 1$. Scope limitations in `Bridge.md:20` are accurate and verified. |

---

## 8. Computational Cross-Reference (`studies/Charge/Charge.py`)

- **Suite 1 (traits, polynomial lifts, uniformizer changes):** 2,583 exact checks PASSED across 18 unramified/tame/wild/degree-2 traits.
- **Suite 2 (log curves, unramified splitting, 2D crossing):** 215 exact checks PASSED on $(\mathbb{P}^1, \{0,1,\infty\})$, $E: y^2 = x^3 + x + 1$ (split, unsplit over $W(\mathbb{F}_{25})$, and non-contact charts), proper-subfield lift over $\mathbb{Z}_2[\sqrt{2}]$, and $(\mathbb{P}^1 \times \mathbb{P}^1, \{t_1 t_2 = 0\})$ with residue cancellation.
- **Suite 3 (IR47 tower $u_{\mathrm{left}}$, $G_{p,k}$, global exact bounds):** 520 exact checks PASSED including wild-over-wild tower transition, exhaustive $G_{p,k}$ grids, and 4 global number-field multi-place models across 9 values of $\eta$.
- **Suite 4 (deliberate failing negative controls):** 6/6 expected failures DETECTED (NC-1 through NC-6 matching Section 6 1-for-1).
- **Totals:** 3,318 positive exact checks, 6 deliberate failing negative controls, 0 floats, exit code 0.
