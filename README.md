# SRPC: Panel-Aware Regularized Calibration

Valid and powerful inference from GWAS summary statistics when the
linkage-disequilibrium (LD) matrix is estimated from a **small reference panel**
(for example a few hundred 1000 Genomes individuals) while the outcome GWAS is
much larger.

## The problem

Summary-statistic methods (TWAS, conditional/joint analysis, Mendelian
randomization with correlated instruments) plug a reference-panel LD matrix into
a formula that inverts it. When the panel is small, that inverse amplifies
sampling noise on the smallest eigenvalues. Ignoring this under-estimates the
variance and inflates type-I error. Correcting the variance (Xue, Shen and Pan,
2023, JASA) restores calibration but at a real cost in power, because the
correction is added on top of an inverse that is itself noisier than it needs to
be.

## What SRPC does

1. **Denoise the LD inverse.** `srpc_ld()` treats eigenvalues below the
   Marchenko-Pastur edge implied by the block's own `p / n0` as sampling noise
   and clips them to the bulk mean. This conditions the inverse and shrinks the
   variance multiplier `c' R^{-1} c` in exactly the directions that carried the
   inflation and little signal.
2. **Propagate the regularization into the variance.** `srpc_test()` reports a
   panel-aware standard error for the regularized estimator actually used, so
   calibration holds by construction rather than by assumption.
3. **Reclaim residual conservativeness genome-wide.** `srpc_calibrate()`
   rescales statistics using the null-dominated bulk, recovering the slack the
   finite-sample correction leaves behind.

## Install

```r
# from a local clone
R CMD INSTALL SRPC
```

## Minimal example

```r
library(SRPC)
Sigma <- srpc_ar1(p = 80, rho = 0.6)          # population LD
beta  <- rep(0, 80); beta[c(20, 40, 60)] <- 0.05
sim   <- srpc_simulate(Sigma, beta, N = 5e4, n0 = 500)

ld <- srpc_ld(sim$R_hat, n0 = 500, method = "clip")
srpc_test(contrast = c(1, rep(0, 79)),        # test the first joint effect
          b_marg = sim$b_marg, ld = ld, N = 5e4)
```

For a TWAS gene test, pass the expression-prediction weights as `contrast`. For
a single conditional effect, pass a unit vector.

## What the validation shows

A genome-wide experiment (80 SNP blocks, n0 = 500, N = 50000, moderate LD,
1750 gene tests per genome averaged over four genomes). After genome-wide
recalibration, so every method controls type-I error at the nominal 0.05:

| method        | type-I (recalibrated) | power at Bonferroni |
|---------------|-----------------------|---------------------|
| naive         | 0.051                 | 0.310               |
| corrected     | 0.052                 | 0.280               |
| **SRPC**      | 0.053                 | **0.319**           |

Before recalibration the naive analysis appears far more powerful (0.83) but
only because its type-I error is 0.22; once that inflation is removed its real
power is no better than the others. At matched, valid type-I, SRPC recovers
about 14% relative power over the variance correction alone.

## Honest limits

- There is an irreducible floor set by `n0`: the panel variance term scales with
  `1 / n0` and no regularization removes that. If SRPC and recalibration still
  leave you underpowered, the binding constraint is the panel size itself, and
  in-sample or biobank-scale LD is the only further lever.
- The regularization corrects **sampling** noise in the LD estimate. It does not
  address **population mismatch** between the panel and the GWAS cohort, which is
  systematic bias that no variance term can absorb. Match ancestry.
- In near-degenerate LD blocks the Marchenko-Pastur clipping is aggressive and
  can over-regularize; the recalibration step is what keeps that from costing
  power.

## Reference

Xue H, Shen X, Pan W (2023). Causal inference in transcriptome-wide association
studies with invalid instruments and GWAS summary data. *JASA* 118(543):1525-1537.
