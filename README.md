# Reproducibility Package: Sharp Uniqueness Thresholds and an Exponent Dichotomy for Nonlinear Matrix Equations

MATLAB code, archived numerical data, and figure-generation scripts accompanying:

> **Sharp Uniqueness Thresholds and an Exponent Dichotomy for the Matrix Equation $X - \sum_{k=1}^m A_k^* X^{-q_k} A_k = Q$**
> Yan Xu and Ze Zhang (2026)

This repository contains the fixed `v1.0.0` snapshot submitted with the manuscript for the **SIMAX Reproducibility Badge**.

## Requirements

- **MATLAB R2026b** (tested on 26.2; compatible with recent MATLAB releases)
- **Symbolic Math Toolbox** (required for exact rational `sym` arithmetic and 80/85/90/150-digit `vpa` verifications)

No Python environment or external third-party toolboxes are required.

## Quick Start (Reproduce Everything)

Run from the root directory of this repository:

```bash
matlab -batch "run('reproduce.m')"
```

Total runtime on a standard desktop CPU is roughly **7 minutes** (dominated by `verify_twoterm_examples.m` at 85-digit `vpa` and `benchmark_common_exp_solvers.m` for $n \in \{50, 200, 500\}$).

## Script-to-Manuscript Mapping

| Script / Data File | Manuscript / Supplement Output | Typical Runtime |
| :--- | :--- | :---: |
| `scripts/verify_interior_contraction.m` | Corollaries 3.6–3.7, Section 6.1, Table SM6 ($\eta(q,\theta)$ with scaled weight $\sigma_\theta=\theta\sigma$, 18 matrix contraction & Fréchet checks, boundary singularity) | ~10 s |
| `scripts/verify_twoterm_examples.m` + `scripts/fig1a_candidates.mat` | Section 6.1 / Fig. 1(a) (21 archived 3-solution candidates), Table 1 (12 pairs at 85-digit `vpa`), 90-digit rank-one determinant log-slopes, Section 6.4 ($2\times 2$ exact `sym` intervals & step-101 relaxation) | ~3 min |
| `scripts/verify_QeqI_multiplicity.m` | Theorem 5.6 asymptotics, Section 6.3, Table SM2, $m=3$ $Q=I_2$ reference check | < 5 s |
| `scripts/benchmark_common_exp_solvers.m` | Section 6.4, Table 2 (Ordinary, Relaxed, $\mathcal{B}$-free gradient+feasibility Restarted NAG with $\tau=0.95$, Matrix-free $\mathcal{G}$-PCG Newton with Armijo backtracking; $n\in\{50,200,500\}$, median of 3 runs) + Part 2 stress tests ($n=2$ gradient restarts & $n=100$ misaligned-$X_0$ Armijo damping) | ~3 min |
| `scripts/verify_rational_certificate.m` | Supplement SM1, Table SM1 (exact $\mathbb{Q}$ Banach contraction boxes for $(q_1,q_2)=(1,3)$) | ~10 s |
| `scripts/verify_QeqI_highprec.m` | Supplement SM2, Tables SM3–SM5 (150-digit `vpa` certification of 3 rank-one SPD solutions, strictly SPD perturbations, and all 3 strictly SPD solutions for $(0.5,12)$ with $Q=I_2$) | ~15 s |
| `scripts/plot_theorems_nme.m` | Regenerates Figures 1(a)–(b) and 2(a)–(b) in `figures/` (vector `.pdf` + 300-dpi `.png`) | ~15 s |

## Individual Script Commands

```bash
matlab -batch "run('scripts/verify_interior_contraction.m')"
matlab -batch "run('scripts/verify_twoterm_examples.m')"
matlab -batch "run('scripts/verify_QeqI_multiplicity.m')"
matlab -batch "run('scripts/benchmark_common_exp_solvers.m')"
matlab -batch "run('scripts/verify_rational_certificate.m')"
matlab -batch "run('scripts/verify_QeqI_highprec.m')"
matlab -batch "run('scripts/plot_theorems_nme.m')"
```

Each script includes built-in assertions and exits with status `0` when all checks pass.

## Repository Structure

```text
.
├── CITATION.cff
├── LICENSE
├── README.md
├── reproduce.m
├── figures/
│   ├── fig1a_threshold.{pdf,png}
│   ├── fig1b_kernel.{pdf,png}
│   ├── fig2a_regions.{pdf,png}
│   └── fig2b_determinant.{pdf,png}
└── scripts/
    ├── benchmark_common_exp_solvers.m
    ├── fig1a_candidates.mat
    ├── plot_theorems_nme.m
    ├── verify_QeqI_highprec.m
    ├── verify_QeqI_multiplicity.m
    ├── verify_interior_contraction.m
    ├── verify_rational_certificate.m
    └── verify_twoterm_examples.m
```

## License

Released under the [MIT License](LICENSE).
