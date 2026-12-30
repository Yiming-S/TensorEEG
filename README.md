# TensorEEG

**Physics-Constrained EEG Simulation and Covariance-Aware Augmentation**

<p align="center">
  <img src="man/figures/cover.svg"
       alt="TensorEEG cover: Simulate, SPD covariance, augmentation footprint, fidelity audit"
       width="100%">
</p>

[![R](https://img.shields.io/badge/R-%E2%89%A53.5.0-blue)](https://cran.r-project.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE.md)
[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25779243.svg)](https://doi.org/10.5281/zenodo.25779243)
[![Tests](https://github.com/Yiming-S/TensorEEG/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/Yiming-S/TensorEEG/actions/workflows/R-CMD-check.yaml)
[![Version](https://img.shields.io/badge/version-0.10.1-orange)](https://github.com/Yiming-S/TensorEEG/blob/main/DESCRIPTION)

[Documentation](https://yiming-s.github.io/TensorEEG/) · [Function reference](https://yiming-s.github.io/TensorEEG/reference/) · [Tutorials](https://yiming-s.github.io/TensorEEG/articles/) · [Python package](https://yiming-s.github.io/TensorEEG-py/)

TensorEEG supports two workflows.

1. **Simulate** physically-consistent synthetic EEG as a 3rd-order tensor
   $\mathcal{X} \in \mathbb{R}^{T \times C \times K}$, with volume-conduction
   geometry, structured oscillations, and trial-wise manifold drift.
2. **Audit** covariance-level data augmentation for cross-session BCI
   transfer through a covariance-aware augmentation family
   (E0 / G0 / G1 / G2 / A0), a six-metric covariance fidelity audit,
   and a shared manifest format for replay in R and Python.

TensorEEG is the companion R package for Yiming Shen's
[Covariance-Aware Augmentation for Cross-Session BCI: A Multi-Dataset Evaluation](https://doi.org/10.3390/sym18121952),
published in *Symmetry* in 2026. The study used separate Python scripts
for the EEG and simulation experiments.

---

## Changes in 0.10.1

Recompute simulations and E0 samples when moving from 0.10.0. The simulator
now preserves the class-specific task and background amplitudes. E0 returns
the samples it calibrated. A0 reports convergence for each session, and G1
reuses one factorization per class. Covariance distances and ratios now
handle small physical units. Replay checks the trial labels, counts, seeds
and status before generating samples.

Both packages now ship the same eight example matrices. The Python examples
use the R reference data from this version onward. To reproduce a run,
record the package version, language, input matrices, parameters and seed.

## Features

| Module | Functions | What they do |
|---|---|---|
| **Augmentation family** | `augment_cov_amplitude_matched_euclidean()` (E0), `augment_cov_riemannian()` (G0), `augment_cov_empirical_tangent()` (G1), `augment_cov_geodesic_mixup()` (G2), `augment_cov_alignment_riemannian()` (A0) | Four ways to generate synthetic covariance matrices and one method for aligning sessions |
| **Fidelity audit** | `audit_covariance_fidelity()` and six standalone metrics | Compare covariance geometry and power. Evaluate decoding accuracy separately. |
| **Manifest replay** | `read_calibration_manifest()`, `replay_from_manifest()` | Read the shared manifest format and repeat a seeded augmentation in R |
| **Drift options** | `generate_drift_rotations()` with `process = "ou"` or `process = "fbm"` | Mean-reverting OU/AR(1) drift (default) or fractional Brownian drift with stationary increments |
| **G0 warning** | Internal `.warn_synthetic_real_ratio()` | Flags ratios of 3:1 or higher with 10–39 anchors. [Shen (2026)](https://doi.org/10.3390/sym18121952) found that the effect of G0 depended on the classifier's covariance estimator. |
| **Bundled examples** | `data(example_anchors)`, `inst/extdata/example_manifest.csv` | Eight 6 x 6 SPD anchors and a 10-row manifest; vignettes and tests run out of the box without external data |

---

## Installation

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("Yiming-S/TensorEEG", build_vignettes = TRUE)
```

To get the vignettes locally you must pass `build_vignettes = TRUE`;
otherwise `vignette(package = "TensorEEG")` will be empty.

---

## Quick start

The shortest end-to-end audit you can run after installation. No
external data required --- the bundled `example_anchors` is enough.

```r
library(TensorEEG)
data(example_anchors)
labels <- readRDS(system.file("extdata", "example_labels.rds",
                              package = "TensorEEG"))

# 1. Augment the anchors four ways.
aug_e0 <- augment_cov_amplitude_matched_euclidean(
            example_anchors, n_aug = 3, g0_sigma = 0.15,
            labels = labels, seed = 1001)
aug_g0 <- augment_cov_riemannian(
            example_anchors, n_aug = 3, sigma = 0.15,
            labels = labels, seed = 1002)
aug_g1 <- augment_cov_empirical_tangent(
            example_anchors, labels, n_aug = 3, sigma = 0.15, seed = 1003)
aug_g2 <- augment_cov_geodesic_mixup(
            example_anchors, labels, n_aug = 3, beta_alpha = 1.0, seed = 1004)

# 2. Run the six-metric fidelity audit on each.
audit <- function(a) audit_covariance_fidelity(
  example_anchors, a$cov, a$anchor)$normalized$log_euclidean

sapply(list(E0 = aug_e0, G0 = aug_g0, G1 = aug_g1, G2 = aug_g2), audit)
#>     E0     G0     G1     G2
#>  0.671  0.609  0.578  0.495
```

Lower values indicate smaller distances to the mean of all eight anchors.
The [published study](https://doi.org/10.3390/sym18121952) also assessed
class-specific references, held-out source trials and decoding accuracy.

---

## The four pieces

### Simulate

`sim_eeg_master()` generates a 3rd-order tensor
$\mathcal{X} \in \mathbb{R}^{T \times C \times K}$ from a physically-
constrained generative process. Three design choices set it apart
from naive additive-noise simulators:

**Volume-conduction physics.** Sources are placed on a Fibonacci grid
on the unit sphere and projected through a forward mixing matrix that
is regularised with Tikhonov smoothing on a normalised graph Laplacian:

$$
\mathbf{A}_\text{smooth} = (\mathbf{I} + \lambda \mathcal{L}_\text{sym})^{-1} \mathbf{A}_\text{raw}.
$$

This gives spatial coherence and rank deficiency that match real EEG.

**Manifold drift.** Trial-to-trial non-stationarity is modeled as a
geodesic walk on $SO(n)$:

$$
\mathbf{A}_k = \mathbf{A}_\text{base} \exp(\theta_k \mathbf{\Omega}_\text{base}),
$$

with $\theta_k$ following an OU/AR(1) process. The output respects
PARAFAC2 structure (shared eigenvalues, evolving eigenvectors). Set
`process = "fbm"` in `generate_drift_rotations()` for fractional Brownian motion.
At `hurst = 0.5` the angle follows ordinary Brownian motion.

**Power calibration.** The simulator removes each channel's mean before
measuring AC power. It calibrates task and background using class 0 as the
baseline. In class 1, task amplitude increases by a factor of 1.5 and
background amplitude falls to 0.8 of baseline. The default neural SNR is
5 dB in class 0 and about 10.46 dB in class 1. The class gains leave the
artifacts unchanged. The 20 Hz EMG filter requires `fs > 40` Hz.

### Augment

Four methods generate synthetic matrices. A0 aligns the original trials.

| Code | Function | Operation |
|---|---|---|
| **E0** | `augment_cov_amplitude_matched_euclidean()` | Add Euclidean noise and calibrate the median distance to the G0 target |
| **G0** | `augment_cov_riemannian()` | Isotropic tangent jitter at each anchor; legacy log-Euclidean baseline |
| **G1** | `augment_cov_empirical_tangent()` | Class-aware Gaussian in tangent coordinates with Ledoit--Wolf shrinkage |
| **G2** | `augment_cov_geodesic_mixup()` | Log-Euclidean interpolation between two anchors of the same class |
| **A0** | `augment_cov_alignment_riemannian()` | Transductive Riemannian alignment of source covariances to the (unlabeled) target session mean |

E0 and G0 can use unlabeled source covariances. G1 and G2 require class
labels. A0 also needs an unlabeled target session. Check the E0 diagnostic
for the achieved ratio and the A0 diagnostics for both residuals. A warning
indicates that a requested tolerance was missed.

### Audit

`audit_covariance_fidelity()` returns six metrics in one call:

- **log-Euclidean distance** to a reference covariance (the mean of the supplied anchors by default),
- **affine-invariant Riemannian distance** to the same reference,
- **eigenvalue correlation** with the reference,
- **trace ratio** (synthetic mean over reference),
- **condition-number ratio**, and
- **anchor-perturbation distance** (mean log-Euclidean distance from
  each synthetic to its anchor).

Every distance is also reported dimension-normalised by
$\sqrt{p(p+1)/2}$ so audits across datasets with different channel
counts can be compared. The six standalone metric functions
are exported individually if you want to mix them into a custom
pipeline.

### Replay

The Python protocol driver for [Shen (2026)](https://doi.org/10.3390/sym18121952)
in the study's code archive (`scripts/protocol/`) writes a
`calibration_manifest.csv` recording, for every
$(\text{dataset}, \text{subject}, \text{budget}, \text{resample}, \text{method}, \text{class})$
cell, the source-trial ids, per-method seed, and augmentation ratio.

`read_calibration_manifest()` parses the CSV. Pass one cell, the source
covariances, labels and original augmentation settings to
`replay_from_manifest()`. The default ratio comes from the manifest.
For method seeds above the R integer limit, the result records both the
original seed and the seed used by R. Compare a direct R call using
`params$seed`. Python uses a different random number generator.

A0 is intentionally not replayable from manifest seeds alone (it
needs the target session covariances), so it is documented as a
supplement-only routine.

---

## Vignettes

```r
browseVignettes("TensorEEG")
```

| Vignette | What it walks through |
|---|---|
| [`tensoreeg-validation`](https://yiming-s.github.io/TensorEEG/articles/tensoreeg-validation.html) | Spatial and temporal covariance validation of `sim_eeg_master()` --- volume conduction, low-rank source structure, ACF peaks at the configured target frequencies |
| [`covariance-audit`](https://yiming-s.github.io/TensorEEG/articles/covariance-audit.html) | The end-to-end E0 / G0 / G1 / G2 fidelity audit on the bundled `example_anchors`, reproducing the ranking shown above |
| [`manifest-replay`](https://yiming-s.github.io/TensorEEG/articles/manifest-replay.html) | Read the bundled manifest, replay each method in R and compare G2 with a direct seeded R call |

---

## Testing

```r
# from package root, with devtools installed:
devtools::test()
```

The tests cover simulation, covariance conversion, all four augmentation
methods, alignment, the six fidelity measures and seeded replay.

---

## Citation

For the current 0.10.1 source, cite the published article and record your
Git commit. The following software citation applies to the archived 0.10.0 release.

> Shen, Y. (2026). *TensorEEG* (v0.10.0) [Computer software]. Zenodo. [https://doi.org/10.5281/zenodo.25779244](https://doi.org/10.5281/zenodo.25779244)

[All versions on Zenodo](https://doi.org/10.5281/zenodo.25779243) · [GitHub release](https://github.com/Yiming-S/TensorEEG/releases/tag/v0.10.0)

If you use TensorEEG in published work, please cite the
[article](https://doi.org/10.3390/sym18121952) and the software version you used.
Run `citation("TensorEEG")` in R to display both references.

```bibtex
@article{Shen2026Covariance,
  author  = {Shen, Yiming},
  title   = {Covariance-Aware Augmentation for Cross-Session {BCI}: A Multi-Dataset Evaluation},
  journal = {Symmetry},
  year    = {2026},
  volume  = {18},
  number  = {12},
  pages   = {1952},
  doi     = {10.3390/sym18121952},
  url     = {https://doi.org/10.3390/sym18121952}
}

@software{ShenTensorEEG2026,
  author    = {Shen, Yiming},
  title     = {{TensorEEG}},
  version   = {0.10.0},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25779244},
  url       = {https://doi.org/10.5281/zenodo.25779244}
}
```

---

## References

Shen, Y. (2026). Covariance-Aware Augmentation for Cross-Session BCI: A Multi-Dataset Evaluation.
*Symmetry, 18*(12), 1952. [https://doi.org/10.3390/sym18121952](https://doi.org/10.3390/sym18121952)

### Background

1. Harshman, R. A. (1972). *PARAFAC2: Mathematical and technical
   notes*. UCLA Working Papers in Phonetics.
2. Lütkepohl, H. (2005). *New Introduction to Multiple Time Series
   Analysis*. Springer.
3. Uhlenbeck, G. E., & Ornstein, L. S. (1930). On the theory of the
   Brownian motion. *Physical Review*, 36(5), 823--841.
4. Higham, N. J. (2008). *Functions of Matrices: Theory and
   Computation*. SIAM.
5. Chung, F. R. K. (1997). *Spectral Graph Theory*. American
   Mathematical Society.
6. Nunez, P. L., & Srinivasan, R. (2006). *Electric Fields of the
   Brain: The Neurophysics of EEG* (2nd ed.). Oxford University Press.
7. Barachant, A., Bonnet, S., Congedo, M., & Jutten, C. (2011).
   Multiclass brain-computer interface classification by Riemannian
   geometry. *IEEE Transactions on Biomedical Engineering*, 59(4),
   920--928.
8. Mandelbrot, B. B., & Van Ness, J. W. (1968). Fractional Brownian
   motions, fractional noises and applications. *SIAM Review*, 10(4),
   422--437.
9. Ledoit, O., & Wolf, M. (2004). A well-conditioned estimator for
   large-dimensional covariance matrices. *Journal of Multivariate
   Analysis*, 88(2), 365--411.

---

## License

MIT. See [LICENSE.md](LICENSE.md).

---

**Maintainer:** [Yiming Shen](https://yimings.com.cn) · ORCID [0009-0004-6282-3755](https://orcid.org/0009-0004-6282-3755) · Project page: [yimings.com.cn/portfolio/2024-r-package-TensorEEG/](https://yimings.com.cn/portfolio/2024-r-package-TensorEEG/)
