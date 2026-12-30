# Progressive Taxation, Earnings Inequality, and Demand-Led Stability

**Replication code and numerical results** for *Can Progressive Taxation Be Expansionary? Earnings Inequality, Fiscal Composition, and Demand-Led Stability*, by Júlio Fernando Costa Santos and Marina da Silva Sanches, accepted for publication in the *Journal of Post Keynesian Economics*.

This repository implements the demand-led model with production workers and managers, alternative fiscal closures, a progressive tax response to earnings inequality, the tax-only counterfactual, local-stability tests and the policy-switch simulation. The manuscript's numerical results are documented in machine-readable form. The journal DOI will be added when available.

## Reproduce the analysis

Run the following commands from the repository root in MATLAB:

```matlab
addpath(fullfile(pwd, 'matlab'))
test_JPKE_R3
run_JPKE_R3
```

The numerical runner reads `data/benchmarks/` and writes **generated** tables, diagnostics and one vector-PDF policy-switch figure to `outputs_R3/`. The `results/` directory retains the authors' numerical snapshots for comparison. The committed PDFs are not overwritten. See [validation notes](docs/VALIDATION.md) for the scope and limits of earlier checks.

## Generate *only* the final manuscript figures

Run this separate MATLAB entry point:

```matlab
addpath(fullfile(pwd, 'matlab'))
run_JPKE_final_figures
```

It produces **exactly six vector PDF files** in `outputs_final_figures/` and does not create exploratory plots, quiver alternatives, PNG/EPS previews or extra numerical tables:

| Final PDF | Figure content |
|---|---|
| `F1.pdf` | Fixed-progressivity D0 phase portrait (streamlines) |
| `F2.pdf` | Inequality-responsive D1 phase portrait (streamlines) |
| `F3.pdf` | Two-panel parameter-space stability classification map |
| `F4a.pdf` | Critical progressivity: three-dimensional surface |
| `F5b.pdf` | Critical progressivity: filled-contour representation |
| `Figure_4_policy_switch.pdf` | Policy-switch counterfactual and distributional path |

**Figure reproduction:** the generator uses the existing governing equations, reference parameter values and plot routines, with export restricted to these six final PDFs. In particular, the F3–F5b parameter scans can be computationally intensive; do not reduce their grids when reproducing publication-quality outputs. The PDF plots committed in `figures/` are the author-supplied manuscript copies, retained as visual references. The new six-PDF runner has been statically checked but **has not yet been executed in MATLAB** in this environment. Output appearance can vary across MATLAB releases; authors should visually compare generated plots with the committed copies before declaring figure reproduction verified.

The figure-only runner writes to a dedicated Git-ignored directory; it does **not** overwrite the six committed publication PDFs.

## Repository structure

| Folder | Contents |
|---|---|
| `matlab/` | Model functions, numerical solvers, regression tests, results runner and figure-only runner |
| `data/benchmarks/` | Three source benchmark CSVs needed for regression checks |
| `results/` | Full-precision numerical tables, MATLAB results snapshot and original validation log |
| `figures/` | Only the six PDF images used in the manuscript |
| `docs/` | Numerical-validation and figure-reproduction notes |

## Reproducibility and interpretation

Economic admissibility, local dynamic stability and the sign of the utilization response are distinct concepts. The tax-only stability interval is conditional on the scanned parameter range; the average-tax-rate-neutral decomposition is a local comparative static, not an independent equilibrium-stability test. Public-debt convergence is evaluated separately. Read [VALIDATION.md](docs/VALIDATION.md) before interpreting the numerical diagnostics.

MATLAB **R2021a or newer** is recommended for final-figure export (`exportgraphics`, `tiledlayout`, `subtitle`). Compatibility across operating systems and releases has not been exhaustively tested. The authors' reference numerical outputs were generated separately and were **not independently rerun** while preparing this repository.

## Citation and software rights

The citation metadata are provided in [`CITATION.cff`](CITATION.cff). A GitHub software release and archival DOI have not yet been issued. No open-source license has been selected: a software license should be agreed upon by both authors before unrestricted reuse is authorized. Public visibility alone does not establish permission to reuse the code.
