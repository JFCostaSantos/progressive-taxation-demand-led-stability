# Validation record and limitations

## Recorded numerical checks

The author-supplied `results/R3_validation_log.txt` reports:

- Original benchmark regression: maximum absolute difference `3.3306690738755e-16`.
- Analytical/numerical Jacobian: maximum difference `2.3028003115488e-11`.
- One economically admissible D1 root in the benchmark calibration.
- Four-channel sum and finite-difference comparison passed.
- Tax-only locally stable interval within `mu_theta ∈ [0,1]`: approximately `(0.284556306034,1)`.
- D1 → D0 policy switch: the employment-admissibility boundary (`e=1`) at model time `55.7046222245`.
- Maintained D1 and constant initial D1 tax level: integration until `t=100` without stopping events.

These are **previously recorded results**, not a fresh execution in the repository-publication environment. Use MATLAB and compare generated CSVs with the committed full-precision tables to validate a new run.

## Final-figure generation and verification

The dedicated `run_JPKE_final_figures.m` uses existing model functions and outputs only:

`F1.pdf`, `F2.pdf`, `F3.pdf`, `F4a.pdf`, `F5b.pdf`, `Figure_4_policy_switch.pdf`.

F1 and F2 preserve the original STREAMSLICE phase-field renderer, removing the unsubmitted quiver variants. F3 preserves the two-panel parameter-space classification calculation. F4a and F5b are generated from the same critical-policy-response grid. The policy-switch figure uses the same integration and graph layout, exported directly as vector PDF rather than intermediate EPS/PNG. This direct export may affect PDF cropping or rendering but not the computed trajectories.

The required grid settings for the stability figures are restored in the figure-only runner (`mapGridN=241`, `surfaceGridN=21`, `surfaceMuGridN=21`); these scans may take substantial computing time.

**Status:** All six published PDF files exist in `figures/`. The figure-only script and its filenames/dependencies were checked statically; execution in MATLAB, byte-level identity and visual parity **have not been independently established**. A complete figure audit requires an author to run the figure-only script and visually inspect the six new PDFs.

## Scope and cautions

1. Root admissibility and local stability are distinct criteria.
2. The tax-only stable interval describes a bounded numerical parameter scan, not a global analytical theorem.
3. Tax-only progressivity may stabilize the system even with a negative total utilization response to inequality.
4. The average-tax-rate-neutral exercise isolates local demand channels; it is not a separate dynamic-equilibrium result.
5. The counterfactual figure displays model times 0–20; the full numerical simulation reaches the admissibility boundary later.
6. Public debt is recursive and requires its own convergence/admissibility conditions.
7. Numerically regenerated PDF plots must be compared visually with the committed manuscript copies. No MATLAB run took place during this preparation.
