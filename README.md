# NISDE Project — First order strong approximations of scalar SDEs in a domain

Course project for **MATH-450 Numerical Integration of Stochastic Differential Equations** (EPFL, Fall 2026).

We study and reproduce the paper by A. Neuenkirch and L. Szpruch, *First order strong approximations of scalar SDEs defined in a domain* (Numerische Mathematik, 2014). The paper combines two steps:

1. A **Lamperti transformation**, which turns an SDE with non-Lipschitz coefficients into an SDE with additive noise.
2. A **drift-implicit (backward) Euler–Maruyama scheme**, applied to the transformed SDE.

The resulting scheme stays inside the domain of the SDE and converges strongly with **order one**. Examples include CIR, CEV, Heston-3/2, Wright–Fisher and Aït-Sahalia.

## Repository structure

```
├── ROADMAP.md     project plan, task split and timeline
├── docs/          project rules and the paper (PDF + Markdown)
├── src/           models, numerical schemes, convergence and MLMC utilities
├── experiments/   one script per numerical experiment (E1–E7)
├── figures/       generated figures (do not edit by hand)
├── report/        LaTeX report (main.tex, refs.bib)
└── slides/        individual presentation slides
```

## Experiments

| Script | Description |
|---|---|
| `e1_cir_reproduction.py` | Reproduction of Fig. 1 of the paper (CIR, strong L² error) |
| `e2_cir_error_measures.py` | Error measured as the maximum over the time grid and on the original variable y, with confidence intervals |
| `e3_scheme_comparison.py` | Comparison with Euler–Maruyama, backward Euler–Maruyama on y and the drift-implicit Milstein scheme |
| `e4_feller_sensitivity.py` | Sensitivity of the convergence order to the Feller ratio 2κθ/σ² |
| `e5_other_example.py` | A second example from the paper (CEV or Wright–Fisher) |
| `e6_weak_error.py` | Weak error test against the exact value of E[y(T)] |
| `e7_mlmc.py` | Multilevel Monte Carlo on CIR |

## Usage

Run each experiment from the repository root:

```bash
python -m experiments.e1_cir_reproduction
```

Figures are written to `figures/`.

## Authors

`<Member A>` · `<Member B>`

## License

GPL-3.0, see `LICENSE`.
