# Depth-Uniform Exponential Decay of Conditional Mutual Information in 1D Amplitude-Damped Haar-Random Circuits

**PC-90222 · Quantum information & computation**

We resolve the low-noise ($0 < \gamma < 3/5$), arbitrary-subset conditional mutual information problem for one-dimensional amplitude-damped Haar-random brickwork circuits (extending Pu, Wang, Dong, Wu, and Lv, [arXiv:2612.01582v1](https://arxiv.org/abs/2612.01582v1), Supplement V, Theorem 2 from $3/5 \le \gamma < 1$ and full intervening buffers to all $0 < \gamma < 3/5$, idle boundary sites, and arbitrary pairwise disjoint conditioning sets):

**Theorem.** Fix any amplitude-damping rate $0 < \gamma < 3/5$. On an open chain of $n \ge 2$ qubits initialized in $|0^n\rangle$, apply $d \ge 1$ brickwork layers of independent Haar-random $U(4)$ gates (with unmatched boundary sites idle during the unitary layer) and independent single-qubit amplitude damping $\mathcal{N}_\gamma$ on every site after every layer, followed by computational-basis readout $X \in \{0, 1\}^n$. With explicit constants $C_\gamma, \xi_\gamma > 0$ given by Eq. (2) of [PROOF.md](PROOF.md) and $p_\gamma = 4$, for all integers $n \ge 2$, $d \ge 1$, $\ell \ge 1$ and all pairwise disjoint $A, B, C \subseteq \{1, \dots, n\}$ with $A, C \neq \emptyset$ and $\operatorname{dist}(A, C) \ge \ell$,

$$\mathbb{E}_{\mathcal{C}} I_{\mathcal{C}}(X_A : X_C \mid X_B) \le C_\gamma\, n^4 \exp(-\ell / \xi_\gamma)$$

(with $I_{\mathcal{C}}$ in bits, computed for each circuit realization $\mathcal{C}$ before taking the circuit expectation).

## Proof Architecture

[PROOF.md](PROOF.md) establishes the theorem in seven sections:

1. **Two-direction chain-rule reduction to partial interior buffers (§2):** Expanding $A, C$ into $\le n^2$ singleton pairs and embedding exterior conditioning sets $D_-, D_+$ via $I(X_j : X_i \mid X_D) \le I(X_{D_-\cup\{j\}} : X_{\{i\}\cup D_+} \mid X_S)$ followed by outward site ordering reduces any disjoint triple $(A, B, C)$ (including exterior or interleaved $B$) to at most $n^4$ two-site terms $I(X_{j'} : X_{i'} \mid X_{S'})$ with $i' - j' \ge \ell$ and $S' \subseteq \{j'+1, \dots, i'-1\}$.
2. **Shallow circuits ($d \le 2 K$, $K = \lceil 100 / \gamma^2 \rceil$) via Doeblin readout splitting (§3):** Across blocks of $W = 4 K \ge 2 d$ sites, pre-final-damping backward cones are disjoint while the final readout channel sends every block input on $D$ to all-zeros with common probability $\ge \gamma^{|D|} \ge \gamma^W = \epsilon$. Doeblin coin splitting yields $I(J : T \mid V, Z) \le (1 - \epsilon) I(J : T, Y_D \mid V)$ (4), giving $I(X_j : X_i \mid X_S) \le (1 - \epsilon)^{\lfloor r / W \rfloor}$ for every circuit realization.
3. **Deep circuits ($d \ge 2 K + 1$) via simultaneous subset Pauli second moments on $|z| = 1 + \gamma/3$ (§§4–7):** Interpolating interior channels ($2 \le k \le n - 1$, $t < d$) by $\mathcal{M}_z = \mathcal{R} + z(\mathcal{N}_\gamma - \mathcal{R})$ ensures $z^r \mid D_b(z)$ across all $r = i - j - 1$ intervening sites even when omitted from $S$ (6). Rescheduling idle boundary dampings into $\mathcal{N}_{2\gamma - \gamma^2}$ and tracking $F_\rho(T) = \mathbb{E}\sum_{\operatorname{supp}P \subseteq T}|c_P|^2 \le \prod_{v \in T} w_v$ on $|z| = R = 1 + \gamma/3$, every two layers decrement $x \mapsto \max(0, x - \gamma^2/100)$ across all subsets simultaneously (12), reaching $F_\rho(T) \le (1 + \gamma)^{|T\setminus\{1,n\}|}(1 + 3\gamma/2)^{|T\cap\{1,n\}|}$ after $2 K$ layers (13). After the final Haar layer, weighting by $1/\nu_U(y)$ bounds each interior site's cost by $L = 1 + 3\gamma/10 < 1 + \gamma/3 = R$ (14), and root-of-unity Cauchy extraction yields $(L/R)^{r/2}$ exponential decay in bits.

## Offline Verification

Exact SymPy/rational verification, 12 formal ordered-field theorems in [PC90222.lean](PC90222.lean) (Lean 4.35.0 with Mathlib `v4.35.0`, standard axioms `[propext, Classical.choice, Quot.sound]` only), and Gaussian-integer polynomial / two-copy Haar / dense-circuit CMI cross-checks:

```sh
python3 verify_pc90222.py --lean
python3 cmi_circuit_crosscheck.py
shasum -a 256 -c SHA256SUMS.txt
```

If Mathlib `.olean` artifacts are not pre-populated in `MATHLIB_CACHE`, run `lake exe cache get && lake build` before passing `--lean`.
