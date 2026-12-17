# AI Trajectory — PC-90222 (Depth-Uniform Exponential Decay of Conditional Mutual Information in 1D Amplitude-Damped Haar-Random Circuits)

Date: 2026-12-17 UTC
Model: GPT-6 series (xhigh)
Full redacted session record: [`trace/session_trace.jsonl`](trace/session_trace.jsonl) (327 chronological events, `2026-12-17T12:46:42.299Z` to `2026-12-17T13:05:57.446Z`, carrying original per-event millisecond UTC wall-clock timestamps from the local session log)

## Chronological Summary of Working Sessions

1. **Subset chain-rule reduction and low-noise bottleneck analysis (`2026-12-17T12:46:42.299Z` – Stage 1)**:
   - Analyzed Pu, Wang, Dong, Wu, and Lv (`arXiv:2612.01582v1`, Supplement V) and Lee et al. (`arXiv:2510.06328v2`, Definition 1), identifying why single-step contraction stops near $\gamma = 3/5$ and how partial or exterior conditioning subsets $B$ require reduction without CMI monotonicity.
   - Derived the two-stage chain-rule reduction (§2) mapping arbitrary pairwise disjoint $(A, B, C)$ with $\operatorname{dist}(A, C) \ge \ell$ to at most $n^4$ two-site terms $I(X_{j'} : X_{i'} \mid X_{S'})$ with $i' - j' \ge \ell$ and $S' \subseteq \{j'+1, \dots, i'-1\}$.
2. **Shallow-depth Doeblin readout splitting and deep-circuit Pauli second-moment descent (Stage 2)**:
   - For $d \le 2 K$ ($K = \lceil 100 / \gamma^2 \rceil$), proved deterministic per-block contraction $I(J : T \mid V, Z) \le (1 - \gamma^W) I(J : T, Y_D \mid V)$ across light-cone gaps $W = 4 K \ge 2 d$ via the common all-zero readout mass of $\mathcal{N}_\gamma$.
   - For $d \ge 2 K + 1$, interpolated interior channels ($2 \le k \le n - 1$, $t < d$) on $|z| = R = 1 + \gamma/3$ so $z^r \mid D_b(z)$ across all $r$ intervening sites (including marginalized sites outside $S$), rescheduled idle boundary dampings into $\mathcal{N}_{2\gamma - \gamma^2}$, and proved simultaneous two-layer descent of all subset Pauli second moments $F_\rho(T)$ by $\gamma^2/100$ down to $(1 + \gamma)^{|T\setminus\{1,n\}|}(1 + 3\gamma/2)^{|T\cap\{1,n\}|}$.
3. **Weighted readout bound, Cauchy extraction, and formal Lean 4.35.0 verification (`2026-12-17T13:05:57.446Z` – Stage 3)**:
   - Weighted final-layer outcomes by $1 / \nu_U(y)$ ($\nu_v(y) = (1 + (-1)^y \gamma)/2$) to bound each observed interior site's cost by $L = 1 + 3\gamma/10 < 1 + \gamma/3 = R$, extracted $(L / R)^{r/2}$ decay via root-of-unity Cauchy averages, and converted to bits.
   - Formalized 12 ordered-field theorems in `PC90222.lean` under Lean 4.35.0 (standard axioms only) and verified 139 Bernstein coefficients, 2,702 subset assignments, and Gaussian-integer / two-copy / dense-circuit checks in `verify_pc90222.py` and `cmi_circuit_crosscheck.py`.
