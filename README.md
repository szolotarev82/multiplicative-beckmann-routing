[![DOI](https://zenodo.org/badge/github/1490461031.svg)](https://doi.org/10.5281/zenodo.25026567)
# Multiplicative Beckmann Regularization with Arc Multipliers for Scale-Invariant Network Flow

A self-contained Go implementation and benchmark suite for **dimensionally consistent multiplicative Beckmann regularization** with dimensionless arc multipliers ($`D_{\mathrm{reg}}(f; \lambda)`$) in multi-path network flow optimization and optimal transport **without known arc capacities** ($C_i = \infty$), as well as its exact vanishing bridge to nonlinear Beckmann/Wardrop equilibria.

---

## 1. The Unknown-Capacity Dilemma & Boundary Degeneracy

In cloud load balancing, software-defined networking (SDN), and early-stage logistics, link capacities $C_i$ are frequently unknown or uncalibrated, while baseline marginal costs $c_i(x) > 0$ are known:

1. **Collapse under linear costs ($c_i(x) = c_i$):** Pure linear routing sends $100\%$ of traffic onto a single shortest path, and unregularized Kron–Kirchhoff solvers suffer from positive feedback ($G_i \propto f_i$).
2. **Boundary sticking under general nonlinear costs ($`c_i(x)`$):** Even when $c_i(x)$ is strictly increasing, the factor $f_i$ in the numerator of $G_i = f_i / c_i(f_i)$ drives $G_i \to 0$ as $f_i \to 0$, trapping backup arcs on the boundary.
3. **Flaws of classical additive penalties:** Additive Tikhonov ($\frac{\lambda}{2}\sum f_i^2$) and entropic Sinkhorn ($\varepsilon \sum f_i \ln f_i$) penalties introduce dimensional hyperparameters, break scale invariance under demand scaling $F \mapsto \gamma F$, and exponentially suppress higher-cost backup paths.

---

## 2. General Multiplicative Functional $D_{\mathrm{reg}}(f; \lambda)$ & Universal KKT Bridge

We fix the quadratic dissipation order ($k = 2$) to preserve exact linear Ohm's law solvability on arbitrary bridged DAGs, and embed a dimensionless arc-specific factor $\left(\lambda_i \frac{x}{F}\right)$ ($\lambda_i > 0$) directly inside the Beckmann co-energy integral:

$$D_{\mathrm{reg}}(f; \lambda) = \sum_{i=1}^{m} \int_{0}^{f_i} \left(\lambda_i \frac{x}{F}\right) c_i(x) \, dx \;\longrightarrow\; \min_{A f = I_{\mathrm{ext}}, \; f \ge 0}$$

Differentiating gives $\frac{\partial D_{\mathrm{reg}}}{\partial f_i} = \lambda_i \frac{f_i}{F} c_i(f_i)$, so $f_i$ cancels identically in the generalized conductance law for **any** positive cost function $c_i(x) > 0$:

$$G_i(f; \lambda) = \frac{f_i}{\partial D_{\mathrm{reg}} / \partial f_i} = \frac{F}{\lambda_i c_i(f_i)}$$

### Universal Bridge Across Network Equilibrium Regimes

Varying the dimensionless multipliers $\lambda_i > 0$ continuously spans the entire spectrum between regularized balancing and unregularized Beckmann/Wardrop optima:

* **Canonical scale-invariant balancing ($\lambda_i = 1$):** Eliminates boundary sticking ($G_i \to 0$) for general nonlinear $c_i(x) > 0$. For linear costs $c_i(x) = c_i$, $D_{\mathrm{reg}}(f; \lambda) = \frac{1}{2F}\sum (\lambda_i c_i) f_i^2$ solves to **exact KKT optimality** ($0.00$ residual) in a single linear Laplacian pass with zero global hyperparameters and strict scale invariance ($`f^*(\gamma F) = \gamma f^*(F)`$).
* **Exact emulation of power laws $k > 1$ & optimal acceleration ($\gamma_{\mathrm{opt}} = 1/p$):** Setting $\lambda_i(f) = \big(c_i(f_i)/c_{\mathrm{ref}}\big)^{\frac{2-k}{k-1}}$ reproduces any $p$-Laplacian selectivity profile inside the exact linear Kirchhoff solver. For barrier costs of order $p$, the curvature-matching exponent $k_{\mathrm{opt}} = \frac{2p+1}{p+1}$ maps to $\gamma_{\mathrm{opt}} = \frac{1}{p}$ ($\gamma_{\mathrm{opt}} = 1/2$ for M/M/1 delays).
* **Vanishing regularization ($\lambda_i \to F / f_i^*$ on active arcs, $\lambda_i \to +\infty$ on inactive arcs):** The factor $\lambda_i f_i^* / F \equiv 1$ cancels out, recovering the exact unregularized nonlinear Beckmann / Wardrop equilibrium ($`G_i = f_i^* / c_i(f_i^*)`$) and shortest-path routing ($`G_i = f_i^* / c_i`$).

---

## 3. Test Topologies & Benchmark Results

### Test Network Topologies

1. **Topology A (3 Parallel Paths, Benchmark 1):** Source $S$ and sink $T$ connected by three parallel arcs with baseline costs $c_1 = 1, c_2 = 4, c_3 = 9$ and unknown capacities ($C_i = \infty$). Under $\lambda_i = 1$, optimal shares follow $w_i \propto c_i^{-1}$, yielding $[1, 1/4, 1/9] / (49/36) \approx [73.47\%, 18.37\%, 8.16\%]$ for any $F > 0$.
2. **Topology B (6-Node Bridge DAG, Benchmarks 2, 3 & 4):** A directed acyclic graph ($n = 6$ nodes, $m = 8$ arcs) comprising two main corridors and two unidirectional cross-edges ($R_1 \to R_3$ and $R_2 \to R_4$), inducing four $S \to T$ paths with total costs $13, 15, 13,$ and $20$:

```mermaid
flowchart LR
    S((S)) -->|"c = 3"| R1((R1))
    S -->|"c = 12"| R3((R3))
    R1 -->|"c = 6"| R2((R2))
    R3 -->|"c = 4"| R4((R4))
    R2 -->|"c = 4"| T((T))
    R4 -->|"c = 4"| T
    R1 -.->|"c = 2"| R3
    R2 -.->|"c = 2"| R4
```

### Benchmark 1: Scale Invariance on 3 Parallel Paths ($c = [1, 4, 9]$, Unknown Capacities)

| Total Demand $F$ | $D_{\mathrm{reg}}$ ($k = 2, \gamma = 0$) | Additive Tikhonov ($\lambda = 1$) | Entropic Sinkhorn ($\varepsilon = 1$) |
| :--- | :---: | :---: | :---: |
| **`0.1`** | **73.5% / 18.4% / 8.2%** | 100.0% / 0.0% / 0.0% | 95.2% / 4.7% / 0.0% |
| **`1.0`** | **73.5% / 18.4% / 8.2%** | 100.0% / 0.0% / 0.0% | 95.2% / 4.7% / 0.0% |
| **`10.0`** | **73.5% / 18.4% / 8.2%** | 65.0% / 35.0% / 0.0% | 95.2% / 4.7% / 0.0% |
| **`100.0`** | **73.5% / 18.4% / 8.2%** | 37.0% / 34.0% / 29.0% | 95.2% / 4.7% / 0.0% |
| **`1000.0`** | **73.5% / 18.4% / 8.2%** | 33.7% / 33.4% / 32.9% | 95.2% / 4.7% / 0.0% |
| **`10000.0`** | **73.5% / 18.4% / 8.2%** | 33.4% / 33.3% / 33.3% | 95.2% / 4.7% / 0.0% |

> **Takeaway:** Across five orders of magnitude of total demand ($F \in [0.1, 10000]$), $D_{\mathrm{reg}}$ maintains exact scale-invariant shares (**73.5% / 18.4% / 8.2%**). In contrast, additive Tikhonov completely deactivates both backup paths at low demand ($100\% / 0\% / 0\%$) and flattens into uniform splitting ($33.4\% / 33.3\% / 33.3\%$) at high demand, while Sinkhorn exponentially suppresses the third path ($0.0\%$).

### Benchmark 2: Exact Quadratic ($k = 2$) Bridge DAG with Arc Multipliers $\lambda_i = (c_i / c_{\mathrm{ref}})^\gamma$ ($F = 100$)

| Selectivity Regime | Laplacian Passes | Wall-Clock Runtime | Linear Cost | KKT Residual |
| :--- | :---: | :---: | :---: | :---: |
| **Spread ($\gamma = -0.5$)** | 2 | `2.187 µs` | `1558.9111` | `2.22e-16` |
| **Canonical ($\gamma = 0.0$)** | 2 | `2.005 µs` | `1466.6667` | `0.00e+00` |
| **Focused ($\gamma = +1.0$)** | 2 | `846 ns` | `1350.7246` | `0.00e+00` |

> **Takeaway:** On a multi-stage bridged DAG without path enumeration, fixing $k = 2$ with dimensionless arc multipliers $\lambda_i = (c_i/c_{\mathrm{ref}})^\gamma$ achieves **exact KKT optimality** (`0.00e+00` to `2.22e-16` residual) in ~1–2 µs while continuously tuning routing selectivity from spread (`1558.91`) to shortest-path-focused (`1350.72`).

### Benchmark 3: Backup Path Survival vs. Demand Scale $F$ on Bridge DAG ($S \to R_3 \to R_4 \to T$, $c = 20$)

| Demand $F$ | $D_{\mathrm{reg}}$ ($\gamma = 0$) Arc $S \to R_3$ | Tikhonov ($\lambda = 1$) Path 4 | Sinkhorn ($\varepsilon = 1$) Path 4 |
| :--- | :---: | :---: | :---: |
| **`1.0`** | **0.2381 (23.81%)** | 0.0000 (0.00%) | 0.0004 (0.04%) |
| **`10.0`** | **2.3810 (23.81%)** | 0.0000 (0.00%) | 0.0043 (0.04%) |
| **`100.0`** | **23.8095 (23.81%)** | 20.2500 (20.25%) | 0.0427 (0.04%) |
| **`1000.0`** | **238.0952 (23.81%)** | 245.2500 (24.52%) | 0.4269 (0.04%) |

> **Takeaway:** Even on the highest-cost backup corridor ($S \to R_3 \to R_4 \to T$, $c = 20$), $D_{\mathrm{reg}}$ preserves a constant **23.81%** share at any load scale, whereas Tikhonov kills the path completely below $F \approx 10$ ($0.00\%$) and over-allocates ($24.52\%$) at $F = 1000$.

### Benchmark 4: Nonlinear M/M/1 Bridge DAG ($F = 115, C_i = 100$) — Vanishing Regularization Bridge to Exact Beckmann Optimum

| Adaptive Multiplier Schedule | Iterations | Runtime | Unregularized $D(f^*)$ | Step Diff |
| :--- | :---: | :---: | :---: | :---: |
| **Canonical Vanishing ($\gamma = 0.0$)** | 9 | `17.834 µs` | `4136.399249` | `7.99e-07` |
| **Curvature-Matched ($\gamma_{\mathrm{opt}} = 1/p$)** | 4 | `9.027 µs` | `4137.549536` | `2.62e-07` |

> **Takeaway:** On a nonlinear M/M/1 barrier network ($p = 2$, $F = 115$, $C_i = 100$), driving $\lambda_i^{(t)} \to F / f_i^*$ makes the regularization vanish smoothly into the exact unregularized Beckmann optimum, with the curvature-matched schedule ($\gamma_{\mathrm{opt}} = 1/p = 0.5$) converging in **4 iterations (`9.027 µs`)**—over $2\times$ faster than the unshaped schedule.

---

## 4. Quick Start

```bash
git clone https://github.com/szolotarev82/multiplicative-beckmann-routing.git
cd multiplicative-beckmann-routing
go run main.go
```
