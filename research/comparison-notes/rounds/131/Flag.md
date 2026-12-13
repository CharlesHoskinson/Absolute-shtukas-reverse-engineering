# Rotation flags in degree five

[Guide](Studies.md) · [Finite checks](Flag.py) · Conditional deduction pending independent review.

## 1. Independent Algebraic Invariant: Flag-Intersection Matrix and Hecke Trace

Let $p$ be a prime, $f \ge 1$, $Q = p^f$, $k = \mathbb{F}_Q$, $V = k^n$, and let $F : V \to V$ denote coordinatewise $p$-power Frobenius ($x \mapsto x^p$, so $F^f = \mathrm{id}_V$). Let $\mathcal{F}(V)$ be the set of complete flags $A = (0 = A_0 \subset A_1 \subset \dots \subset A_n = V)$ with $\dim_k A_i = i$.

### 1.1 Flag-intersection dimension matrix $M(w)$
For $A, B \in \mathcal{F}(V)$, the relative position $w = \mathrm{pos}(A, B) \in S_n$ (`rounds/117/Flags.md:18-20`) is uniquely characterized by its $(n+1) \times (n+1)$ **flag-intersection dimension matrix** (using 0-based indices $0 \le i, j \le n$ and $w$ acting on $\{0, \dots, n-1\}$):
$$M(w)_{i, j} := \#\{l \in \{0, \dots, j-1\} : w(l) < i\} = \dim_k(A_i \cap B_j).$$
Equivalently, the discrete cross-difference
$$M(w)_{i+1, j+1} - M(w)_{i, j+1} - M(w)_{i+1, j} + M(w)_{i, j} = \mathbf{1}[w(j) = i]$$
recovers the permutation matrix of $w$ uniquely. For $g_A, g_B \in \mathrm{GL}_n(k)$ with $A = g_A B_0$, $B = g_B B_0$ ($B_0$ standard upper triangular), $\mathrm{pos}(A, B) = w \iff g_A^{-1} g_B \in B_0 P_w B_0$ where $P_w e_l = e_{w(l)}$, so composition satisfies $(uv)(l) = u(v(l))$.

### 1.2 Iwahori–Hecke trace proof of the counting identities
Define linear operators $T_w$ ($w \in S_n$) and $F_{\mathrm{op}}$ on $\mathbb{C}[\mathcal{F}(V)]$ by $(T_w)_{A, B} = \mathbf{1}[\mathrm{pos}(A, B) = w]$ and $(F_{\mathrm{op}})_{A, B} = \mathbf{1}[A = FB]$. Let $s_j = (j, j+1)$ ($0 \le j \le n-2$) and write $\ell(w) = \#\{a < b : w(a) > w(b)\}$ for Coxeter length.

**Lemma 1 (Bruhat rank-jump and Hecke relations).** Let $s = s_j$ and $v \in S_n$.
1. *Left multiplication ($s_j v$):* Changing only the $(j+1)$-plane of $A$ induces a filtration on the 2-plane $A_{j+2}/A_j$ jumping at $r_1 = \min(v^{-1}(j), v^{-1}(j+1))$ and $r_2 = \max(v^{-1}(j), v^{-1}(j+1))$. Hence:
   - if $\ell(sv) > \ell(v)$ (i.e. $v^{-1}(j) < v^{-1}(j+1)$), then $T_s T_v = T_{sv}$;
   - if $\ell(sv) < \ell(v)$ (i.e. $v^{-1}(j) > v^{-1}(j+1)$), then $T_s T_v = Q T_{sv} + (Q - 1) T_v$.
2. *Right multiplication ($v s_j$):* Symmetrically on the second flag $B$:
   - if $\ell(vs) > \ell(v)$ (i.e. $v(j) < v(j+1)$), then $T_v T_s = T_{vs}$;
   - if $\ell(vs) < \ell(v)$ (i.e. $v(j) > v(j+1)$), then $T_v T_s = Q T_{vs} + (Q - 1) T_v$.
3. *Exact $M(w)$ step transformation:* Whenever $w^{-1}(j) > w^{-1}(j+1)$ and $s w s \ne w$, put $v = s w$ and $t = s w s = v s$. Then $\ell(v) = \ell(w) - 1$, $\{w(j), w(j+1)\} \ne \{j, j+1\}$ so $v(j) < v(j+1) \iff w(j) < w(j+1)$, and:
   $$M(v)_{r, c} - M(w)_{r, c} = \mathbf{1}\!\big[r = j+1 \text{ and } w^{-1}(j+1) < c \le w^{-1}(j)\big],$$
   $$M(t)_{r, c} - M(v)_{r, c} = \begin{cases} -\mathbf{1}\!\big[c = j+1 \text{ and } v(j) < r \le v(j+1)\big], & w(j) < w(j+1) \text{ (}\ell(t) = \ell(w)\text{)}, \\ +\mathbf{1}\!\big[c = j+1 \text{ and } v(j+1) < r \le v(j)\big], & w(j) > w(j+1) \text{ (}\ell(t) = \ell(w) - 2\text{)}. \end{cases}$$
   In particular, at a double descent ($w(j) > w(j+1)$), $M(t) \ge M(v) \ge M(w)$ entrywise, certifying the strict Ehresmann–Bruhat chain $t <_{\mathrm{B}} v <_{\mathrm{B}} w$.

**Proposition 2 (Hecke trace identity; cf. `rounds/117/Flags.md:28-35`).** Let $c(w) := \#\{A \in \mathcal{F}(V) : \mathrm{pos}(A, FA) = w\}$. Then:
1. $c(w) = \mathrm{Tr}(T_w F_{\mathrm{op}})$, and $F_{\mathrm{op}}$ commutes with every $T_w$ because $F$ is a semilinear bijection preserving subspace intersection dimensions.
2. Whenever $w^{-1}(j) > w^{-1}(j+1)$ and $s_j w s_j \ne w$, putting $v = s_j w$ and $t = s_j w s_j$:
   $$c(w) = \begin{cases} c(t) & \text{if } w(j) < w(j+1), \\ Q c(t) + (Q - 1) c(v) & \text{if } w(j) > w(j+1). \end{cases}$$
3. At a double descent, $c(s_j w) = c(w s_j)$ identically.

*Proof.* Write $w = s_j v$ with $\ell(w) = \ell(v) + 1$, so $T_w = T_{s_j} T_v$. Since $F_{\mathrm{op}}$ commutes with $T_v$ and trace is cyclic,
$$c(w) = \mathrm{Tr}(T_{s_j} T_v F_{\mathrm{op}}) = \mathrm{Tr}(T_v T_{s_j} F_{\mathrm{op}}).$$
Substituting Lemma 1(2) for $T_v T_{s_j}$ yields (2). At a double descent, $\ell(t) = \ell(v) - 1 = \ell(w s_j) - 1$, so $T_{s_j w} = T_t T_{s_j}$ and $T_{w s_j} = T_{s_j} T_t$, giving $c(s_j w) = \mathrm{Tr}(T_t T_{s_j} F_{\mathrm{op}}) = \mathrm{Tr}(T_{s_j} T_t F_{\mathrm{op}}) = c(w s_j)$. $\square$

### 1.3 Direct sums, standard cycles, single cycles, and duality
Directly from $M(w)$ (`rounds/117/Flags.md:37-41`, `rounds/118/Descent.md:17`):
- **Direct sum:** If $w = w_1 \oplus w_2 \in S_{n_1+n_2}$, then $M(w)_{n_1, n_1} = n_1$, so $\dim(A_{n_1} \cap FA_{n_1}) = n_1 \iff FA_{n_1} = A_{n_1}$. By finite-field Galois descent ($W = W^F \otimes_{\mathbb{F}_p} k$), the map $A \mapsto (A_{n_1}, A|_{A_{n_1}}, A/A_{n_1})$ gives an exact bijection to $\mathrm{Gr}(n_1, \mathbb{F}_p^{n_1+n_2}) \times X(w_1)(k) \times X(w_2)(k)$, hence
  $$c(w_1 \oplus w_2) = \binom{n_1 + n_2}{n_1}_p c(w_1) c(w_2).$$
  In particular, $c(w_1 \oplus w_2) > 0 \iff c(w_1) > 0 \text{ and } c(w_2) > 0$.
- **Standard cycle $\gamma_l = (1, 2, \dots, l-1, 0)$:** From $M(\gamma_l)_{j+1, j} = j$ and $M(\gamma_l)_{j, j} = j-1$ ($1 \le j < l$), $\mathrm{pos}(A, FA) = \gamma_l \iff A_j = \mathrm{span}(v, Fv, \dots, F^{j-1}v)$ with $v, \dots, F^{l-1}v$ linearly independent over $k$. Since $F^f = \mathrm{id}$, $l > f \implies c(\gamma_l) = 0$. For $l \le f$, picking $\mathbb{F}_p$-linearly independent coordinates $a_1, \dots, a_l \in \mathbb{F}_{p^f}$ gives a nonvanishing Moore determinant (any nonzero linearized polynomial $\sum_{i=0}^{l-1} c_i X^{p^i}$ has degree $\le p^{l-1} < p^l$), so $c(\gamma_l) > 0$.
- **Single $n$-cycle with $n \le f$ (`rounds/117/Flags.md:14,41`):** Taking only $t$-moves (valid since $Q, Q-1 > 0 \implies c(w) \ge c(t)$ at every step), left-to-right promotion lowers the first entry $w(i) > i+1$ without changing entries $< i$ and preserves single-cycle type, terminating at $\gamma_n$; thus $c(w) \ge c(\gamma_n) > 0$. In particular, for $f = 5$, both $\mathrm{rot}(2, 1) = \gamma_2$ and $\mathrm{rot}(5, 2)$ (a single 5-cycle reducing to $\gamma_5$ in 3 $t$-moves) satisfy $c > 0$.
- **Duality:** For $A^\perp_i = A_{n-i}^\perp$, $\dim(A^\perp_i \cap FA^\perp_j) = i + j - n + \dim(A_{n-i} \cap FA_{n-j}) = M(w_0 w w_0)_{i, j}$ where $w_0(r) = n - 1 - r$. Thus $c(w_0 w w_0) = c(w)$, and $w_0 \mathrm{rot}(n, m) w_0 = \mathrm{rot}(n, n - m)$.

---

## 2. Labeled-Digraph Order-Embedding Invariant and Crossing Lemma

To analyze `rounds/120/Five.md:20-66` without array-index handwaving, represent any intermediate state on a surviving vertex subset $S \subseteq \{0, \dots, n-1\}$ ($|S| = N$) by a pair $(L, \pi)$, where $L : \{0, \dots, N-1\} \xrightarrow{\sim} S$ is the current vertex ordering and $\pi : S \xrightarrow{\sim} S$ is the outgoing-arrow bijection. The positional permutation is
$$w(L, \pi) := L^{-1} \circ \pi \circ L \in S_N.$$

**Lemma 3 (One-line conjugation and outgoing-exchange identity).** Let $0 \le j \le N-2$, $s = s_j$, $\tau = (L_j\ L_{j+1}) \in \mathrm{Sym}(S)$, and $L' := L \circ s = \tau \circ L$. Then:
1. $w(L', \pi) = s \, w(L, \pi) \, s = t$ (swapping adjacent vertices in $L$ without changing arrows).
2. $w(L', \pi \circ \tau) = (s \circ L^{-1}) \circ (\pi \circ \tau) \circ (\tau \circ L) = s \, w(L, \pi) = v$ (swapping adjacent vertices in $L$ and exchanging the outgoing arrows of $L_j$ and $L_{j+1}$, including the self-pointing case $\pi(L_{j+1}) = L_j \implies (\pi \circ \tau)(L_j) = L_j$).

*Remark (why `ws` fails even though $c(sw) = c(ws)$).* Replacing $v = s w$ by $w s = s(s w s)$ keeps values fixed while swapping inputs, which corresponds to $\pi' = \tau \circ \pi$ (exchanging *incoming* arrows of $L_j, L_{j+1}$): for the prefix endpoint $p_r = L_r$ ($r < j$) with $w(r) = j+1$, $(ws)(r) = j+1 \ne j$, severing the pointer from $p_r$ to the moving vertex $L_{j+1}$.

**Lemma 4 (Order-Preserving Crossing Lemma; formalizing `rounds/120/Five.md:22-24,64`).** Suppose $S$ is initially listed in its original order $<_{\mathrm{orig}}$, and a directed prefix $P = (p_0, \dots, p_r)$ ($p_{k+1} = \pi(p_k)$ for $0 \le k < r$) occupies positions $0, \dots, r$, while $S \setminus P$ appears in positions $r+1, \dots, N-1$ in strict $<_{\mathrm{orig}}$ order. Let $v = \pi(p_r) \in S \setminus P$ be promoted left one adjacent swap at a time to position $r+1$. Then:
1. At every crossing where $v = L_{j+1}$ meets $a = L_j$ ($a \in S \setminus (P \cup \{v\})$, $a <_{\mathrm{orig}} v$), both $w^{-1}(j) > w^{-1}(j+1) = r$ (because $\pi(\{p_0, \dots, p_r\}) = \{p_1, \dots, p_r, v\}$ excludes $a$) and $(s_j w s_j)(r) = j \ne j+1 = w(r)$ hold automatically. Thus every plain crossing ($t$-move) is legal.
2. At the moment $v = L_{j+1}$ meets $a = L_j$, the subsequence $L|_{S \setminus (P \cup \{v\})}$ is strictly increasing for $<_{\mathrm{orig}}$. Hence if $\pi(a), \pi(v) \in S \setminus (P \cup \{v\})$ (including the self-pointing case $\pi(v) = a$), the double-descent condition $w(j) > w(j+1)$ is **equivalent** to $\pi(a) >_{\mathrm{orig}} \pi(v)$.
3. Taking a single legal $v$-move at $a$ and $t$-moves at all other crossings places $v$ at position $r+1$, replaces $\pi$ by $\pi \circ (a\ v)$ (keeping $p_r \to v$ intact because $(s_j w)(r) = j$), and preserves the exact $<_{\mathrm{orig}}$ ordering on $S \setminus (P \cup \{v\})$.
4. Upon closing the prefix cycle $p_z = p_0$ ($z \in \{4, 5\}$), $M(w)_{z, z} = z$ and $w = \gamma_z \oplus w_{\mathrm{rem}}$; deleting $P$ leaves $S \setminus P$ in strict $<_{\mathrm{orig}}$ order.

---

## 3. Inductive Proof of the General Permutation Construction (`rounds/120/Five.md:26-66`)

Let $b, s \in \mathbb{Z}_{>0}$ satisfy $3s \le 2b$ (coprimality is not needed for the permutation reduction itself). Put $m = 2b + s$, $n = 5b + 2s = 2m + b$, $q = \lfloor (2b - s)/(4s) \rfloor$, and $h = b$ if $q = 0$ else $b - (2q - 1)s$.

### 3.1 Arithmetic and scheduling bounds (`rounds/120/Five.md:13-18`, `formal/FiveCut.lean:8-21`)
From $3s \le 2b$ and the floor definition $4qs \le 2b - s < 4(q+1)s$:
- $2b - s \ge 2s > 0 \implies q \ge 0$;
- $(4q+1)s \le 2b < (4q+5)s \implies 2qs < b$ strictly;
- if $q = 0$, $3s \le 2b < 5s < 7s$, so $3s \le 2h < 7s$; if $q \ge 1$, subtracting $(4q-2)s$ gives $3s \le 2h < 7s$;
- in $\mathbb{Z}[h, s]$, the exact identity $4(5s(h-s) - h^2) = (2h - 3s)(7s - 2h) + s^2$ holds, so $3s \le 2h < 7s$ and $s > 0$ imply $h > s$ and $h^2 < 5s(h - s)$ strictly;
- $h \equiv b \pmod s$ and $h \le b < n$.

### 3.2 Initial labeling (`rounds/120/Five.md:28-37`)
Partition $\{0, \dots, n-1\}$ into five contiguous increasing blocks:
$$X_i = i,\quad Y_j = b + j,\quad U_i = m + i,\quad V_j = m + b + j,\quad T_i = 2m + i \qquad (0 \le i < b,\; 0 \le j < b + s),$$
ordered $X <_{\mathrm{orig}} Y <_{\mathrm{orig}} U <_{\mathrm{orig}} V <_{\mathrm{orig}} T$. Direct arithmetic mod $n = 5b + 2s$ verifies that $\pi_0(x) = (x + m) \bmod n$ matches `rounds/120/Five.md:35-37`:
$$X_i \to U_i \to T_i \to Y_{s+i},\qquad Y_j \to V_j \to X_j\ (0 \le j < b),\qquad Y_{b+l} \to V_{b+l} \to Y_l\ (0 \le l < s).$$
We prove by induction on $i = 0, 1, \dots, b$ that the scheduled $b$ cycle deletions satisfy every precondition of Lemma 4 and preserve the closed-form state invariants below.

### 3.3 Branch $q = 0$ (`rounds/120/Five.md:41-47`)
Here $3s \le 2b < 5s$, so $s < b$.

**Phase 1 ($0 \le i < s$).** *Invariant $\mathcal{I}_0(i)$:* Surviving vertices (in $<_{\mathrm{orig}}$ order) are $X_k, U_k, T_k$ ($i \le k < b$), all $Y_r$ ($0 \le r < b+s$), $V_r$ ($i \le r < b$), and $V_{b+l}$ ($i \le l < s$); arrows are untouched except $Y_r \to Y_r$ ($0 \le r < i$) and $Y_{b+l} \to Y_{s+l}$ ($0 \le l < i$).
- *Step $i$:* $L_0 = X_i$. Promote $U_i$ (plain). Promote $T_i$ exchanging at $Y_{b+i}$: $Y_{b+i} <_{\mathrm{orig}} T_i$, $\pi(Y_{b+i}) = V_{b+i} >_{\mathrm{orig}} Y_{s+i} = \pi(T_i)$, both outside $P \cup \{T_i\}$ (legal by Lemma 4(2)); yields $T_i \to V_{b+i}$ and $Y_{b+i} \to Y_{s+i}$. Promote $V_{b+i}$ exchanging at $Y_i$: $Y_i <_{\mathrm{orig}} V_{b+i}$, $\pi'(Y_i) = V_i >_{\mathrm{orig}} Y_i = \pi'(V_{b+i})$ ($V_i \ne V_{b+i}$ since $i < b$), legal by Lemma 4(2); yields $V_{b+i} \to V_i$ and $Y_i \to Y_i$. Promote $V_i$ (plain), closing the 5-cycle $(X_i, U_i, T_i, V_{b+i}, V_i)$ and deleting it to establish $\mathcal{I}_0(i+1)$.

**Phase 2 ($s \le i < b$, ordinary cuts).** *Invariant $\mathcal{I}_0'(i)$:* Surviving vertices are $X_k, U_k, T_k, V_k$ ($i \le k < b$) and all $Y_r$ ($0 \le r < b+s$); arrows on $Y$ are $Y_r \to Y_r$ ($0 \le r < s$), $Y_r \to Y_{s+r}$ ($s \le r < i$), $Y_r \to V_r$ ($i \le r < b$), and $Y_{b+l} \to Y_{s+l}$ ($0 \le l < s$).
- *Step $i$:* $L_0 = X_i$. Promote $U_i$ (plain). Promote $T_i$ exchanging at $Y_i$: $\pi(Y_i) = V_i >_{\mathrm{orig}} Y_{s+i} = \pi(T_i)$ (legal); yields $T_i \to V_i$ and $Y_i \to Y_{s+i}$. Promote $V_i$ (plain), deleting the 4-cycle $(X_i, U_i, T_i, V_i)$ to establish $\mathcal{I}_0'(i+1)$.

At $i = b$: $s$ 5-cycles and $b - s$ 4-cycles were removed; survivors are $Y_0, \dots, Y_{s-1}$ (fixed) followed by $Y_s, \dots, Y_{b+s-1}$ carrying $r \mapsto (r + s) \bmod b$, i.e. $\mathrm{id}_s \oplus \mathrm{rot}(b, s)$.

### 3.4 Branch $q \ge 1$ (`rounds/120/Five.md:49-66`)
Here $2qs < b$. The schedule splits into four phases:

**Phase 1 ($0 \le i < (q-1)s$, ordinary cuts; empty if $q = 1$).** Identical to Phase 2 above: each step deletes the 4-cycle $(X_i, U_i, T_i, V_i)$ and sets $Y_i \to Y_{i+s}$. At $i = (q-1)s$, surviving $X_k, U_k, T_k, V_k$ start at $(q-1)s$, all $Y_r$ ($0 \le r < b+s$) and $V_{b+l}$ ($0 \le l < s$) survive, and $Y_r \to Y_{r+s}$ for $0 \le r < (q-1)s$.

**Phase 2 ($(q-1)s \le i < (2q-1)s$, mirrored chains).** Write $i = j s + l$ ($q-1 \le j \le 2q-2$, $0 \le l < s$) and $u = (2q - 2 - j)s + l$. Every step in residue class $l \bmod s$ touches only indices $\equiv l \pmod s$, so the $s$ residue classes evolve independently.
- *Residue-class invariant $\mathcal{C}_l(j)$* (before step $j$ in class $l$, for $q-1 \le j \le 2q-1$): within indices $rs + l$ ($0 \le r \le 2q-1$),
  1. for $0 \le r \le 2q-2-j$: $Y_{rs+l}$ survives, with $Y_{rs+l} \to Y_{(r+1)s+l}$ except when $j = r = q-1$ where $Y_{(q-1)s+l} \to V_{(q-1)s+l} \to X_{(q-1)s+l}$ survives untouched;
  2. for $r = 2q-1-j$ (present iff $j \ge q$): $Y_{(2q-1-j)s+l}$ survives and points to $X_{js+l}$;
  3. for $2q-j \le r \le q-1$: $Y_{rs+l}$ has been deleted (empty for $j \in \{q-1, q\}$);
  4. for $q \le r \le j$: $Y_{rs+l}$ survives and is fixed ($Y_{rs+l} \to Y_{rs+l}$);
  5. for $j+1 \le r \le 2q-1$: $Y_{rs+l} \to V_{rs+l} \to X_{rs+l}$ survives untouched.
  All vertices with index $\ge 2qs$ remain untouched.
- *Inductive step $\mathcal{C}_l(j) \implies \mathcal{C}_l(j+1)$ ($q-1 \le j \le 2q-2$):* Note $i + s = (j+1)s + l < 2qs < b$. Start $L_0 = X_i$, promote $U_i$ (plain).
  - Promote $T_i$ exchanging at $Y_{i+s}$: by (5), $Y_{i+s}$ survives with $\pi(Y_{i+s}) = V_{i+s} >_{\mathrm{orig}} Y_{i+s} = \pi(T_i)$ (legal by Lemma 4(2)); yields $T_i \to V_{i+s}$ and fixes $Y_{i+s} \to Y_{i+s}$.
  - Promote $V_{i+s}$ exchanging at $Y_u$ ($r = 2q-2-j \ge 0$): $V_{i+s} \to X_{i+s}$ ($X_{i+s}$ survives since $i+s > i$).
    - *If $j = q-1$:* $u = i$, and by (1), $\pi'(Y_u) = V_i >_{\mathrm{orig}} X_{i+s}$ ($V_i$ survives and $V_i \ne V_{i+s}$). Exchanging gives $V_{i+s} \to V_i$ and $Y_i \to X_{i+s}$. Plain promotion of $V_i \to X_i$ closes and deletes the 5-cycle $(X_i, U_i, T_i, V_{i+s}, V_i)$ (no $Y$ deleted).
    - *If $j \ge q$ (occurs for $q \ge 2$):* $u < (q-1)s$, and by (1)-(2), $\pi'(Y_u) = Y_{u+s}$ survives with $Y_{u+s} \to X_i$, and $Y_{u+s} >_{\mathrm{orig}} X_{i+s}$ (every $Y$ follows every $X$). Exchanging gives $V_{i+s} \to Y_{u+s}$ and $Y_u \to X_{i+s}$. Plain promotion of $Y_{u+s} \to X_i$ closes and deletes the 5-cycle $(X_i, U_i, T_i, V_{i+s}, Y_{u+s})$.
  In both subcases, $\mathcal{C}_l(j+1)$ holds identically. At $j = 2q-1$ (end of Phase 2): $Y_l \to X_{(2q-1)s+l}$ ($0 \le l < s$); $Y_r$ is deleted for $s \le r < qs$; $Y_r \to Y_r$ is fixed for $qs \le r < 2qs$; all $Y_r, V_r$ for $2qs \le r < b+s$ remain untouched (and $V_r$ for $0 \le r < 2qs$ are all deleted).

**Phase 3 ($(2q-1)s \le i < 2qs$, chain-closing cuts).** Write $i = (2q-1)s + l$ ($0 \le l < s$). Then $i + s = 2qs + l < b + s$ and $2qs + l < b + l$ (strictly, since $2qs < b$).
- Start $L_0 = X_i$, promote $U_i$ (plain). Promote $T_i$ exchanging at $Y_{b+l}$: $Y_{b+l}$ is untouched so $\pi(Y_{b+l}) = V_{b+l}$, while $\pi(T_i) = Y_{2qs+l}$. Even in the boundary overlap regime $2qs + l \ge b$ (where $Y_{2qs+l} = Y_{b+l'}$ with $l' = 2qs + l - b < l$ was already updated in an earlier Phase 3 step), $Y_{2qs+l}$ *survives*, differs from $Y_{b+l}$, lies outside $P = (X_i, U_i)$, and satisfies $V_{b+l} >_{\mathrm{orig}} Y_{2qs+l}$. Thus the exchange is legal by Lemma 4(2) and sets $T_i \to V_{b+l}$ and $Y_{b+l} \to Y_{2qs+l}$.
- Plain promotion of $V_{b+l} \to Y_l$ and $Y_l \to X_i$ closes and deletes the 5-cycle $(X_i, U_i, T_i, V_{b+l}, Y_l)$.

**Phase 4 ($2qs \le i < b$, ordinary cuts; non-empty since $2qs < b$).** Each step deletes the 4-cycle $(X_i, U_i, T_i, V_i)$ and sets $Y_i \to Y_{i+s}$ (legal since $V_i >_{\mathrm{orig}} Y_{i+s}$ and $2qs + s \le i + s < b + s$).

At $i = b$: $(q+1)s$ 5-cycles and $b - (q+1)s$ 4-cycles were removed; all $Y_r$ with $0 \le r < qs$ were deleted (Phase 3 for $[0, s)$, Phase 2 for $[s, qs)$); survivors in $<_{\mathrm{orig}}$ order are $Y_{qs}, \dots, Y_{2qs-1}$ ($qs$ fixed points) followed by $Y_{2qs}, \dots, Y_{b+s-1}$ of length $h = b - (2q-1)s$, carrying $Y_{2qs+r} \mapsto Y_{2qs + ((r+s) \bmod h)}$, i.e. $\mathrm{id}_{qs} \oplus \mathrm{rot}(h, s)$.

By Proposition 2 and Section 1.3, every removed cycle has length $\le 5$, all coefficients in the reduction identities are positive ($Q, Q-1 > 0$), and $c(\mathrm{id}_* \oplus \mathrm{rot}(h, s)) > 0 \iff c(\mathrm{rot}(h, s)) > 0$. This proves the reduction step of `rounds/120/Five.md:13-66` for all $3s \le 2b$. $\square$

---

## 4. Audit of Dependencies (`Cut.md`, `Descent.md`) and Full Induction Closure

For any coprime $(n, m)$ with $0 < m < n$ and $n^2 < 5m(n-m)$, strong induction on $n$ closes as follows (`rounds/120/Five.md:9-18`):
1. **Duality:** If $2m > n$, replace $m$ by $n - m$ (Section 1.3).
2. **Base cases:** If $n = 2m$, then $(n, m) = (2, 1)$; if $2n = 5m$, then $(n, m) = (5, 2)$. Both exist over $\mathbb{F}_{p^5}$ (Section 1.3).
3. **Complement descent (`2n > 5m`; `rounds/118/Descent.md:21-51`):** Put $d = 5m - n$. Then $m < d < 4m$, $d < n$, $\gcd(d, m) = 1$, and $(5m-n)^2 - 5m(4m-n) = n^2 - 5m(n-m) < 0$ identically in $\mathbb{Z}[n, m]$. Auditing `rounds/118/Descent.md:25-43` confirms every detail, including both boundary subcases:
   - when $m < d < 2m$ (e.g. $(7, 2) \to (3, 2)$), the second operation is a balanced sum rather than an intersection, which forces $U_0 \cap U_1 = 0$, so $\dim(U_0 \cap \dots \cap U_{l-1}) = \max(0, d - lm)$ still holds for all $l \ge 1$;
   - when the remainder $b = 0$ in $s + d - m = km + b$, the boundary step $t = f - 1 - k$ has $\dim \tilde{K}_{t-1} + m = \dim Y$, triggering intersection in the rule of `rounds/118/Descent.md:11` and returning $0$, preserving the block induction invariant.
4. **Four-cycle cut (`2m < n < 5m/2` and `2b < 3s`; `rounds/119/Cut.md:5-27`):** Here $b = n - 2m > 0$, $s = m - 2b > 0$, and $4(5s(s+b) - (2s+b)^2) = (3s - 2b)(2b + s) + s^2 > 0$ in $\mathbb{Z}[b, s]$, so $(2s+b, s)$ satisfies $n' < n$, $\gcd(n', s) = 1$, and $(n')^2 < 5s(n' - s)$. Applying Lemma 4 to the 5-interval state $P(a, t, c)$ (`rounds/119/Cut.md:15-17`) verifies each promotion and compression $P(a, t, c) \to P(a-1, t+1, c-1)$ (noting the sharpening $c + t = s + b > b$ strictly, so `rounds/119/Cut.md:23`'s equality branch $c + t = b$ never occurs).
5. **Degree-five cut (`2m < n < 5m/2` and `3s <= 2b`; Section 3):** Reduces to $(h, s)$ with $h < n$, $\gcd(h, s) = 1$, and $h^2 < 5s(h - s)$.

*Geometric meaning of the $2b = 3s$ split.* `Cut.md` preserves the discriminant iff $b/s < (1+\sqrt{5})/2 \approx 1.618$, while the $q = 0$ branch of `Five.md` preserves it iff $b/s > (5-\sqrt{5})/2 \approx 1.382$. Their overlap is $((5-\sqrt{5})/2, (1+\sqrt{5})/2)$, and $3/2$ is the simplest rational cutoff inside it.
