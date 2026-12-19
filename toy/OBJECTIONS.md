# Objections to the four-atom test, and the test that answers each

Hypothesis: with weak data, restraints are needed, and every ensemble derived under them (refinements of resampled data,
posterior samples, Hessian covariances) puts its spread in the soft modes of the restraint network. These look like
physics and chemistry but follow from the estimator. Main test (Figure 1): one condition, 2.0 A, mean I/sigma 3,
nominal weight. Refined repeats, posterior MCMC, posterior Hessian and restraints alone all put 0.81-0.99 of their
variance in the shear; covariance overlaps 0.73-0.99; refinement recovers only the shear among 25 planted directions
(bond modes <= 0.013), intensities 0.86-0.99. (fixed_*.csv)

9. **"MCMC or ensemble refinement would sample real heterogeneity."**
   Posterior samples of single datasets share the restraint network's leading mode (0.81 of variance in the shear;
   overlap 0.98 with the posterior Hessian, 0.82 with the restraints alone). Their spread is uncertainty shaped by the
   restraints. (fixed_modes.csv, fixed_overlap.csv)

Numbers come from `toy/results/` (`python toy/figure.py` prints them); each item names its table. Weights are those chosen by free-reflection log-likelihood unless stated.

1. **"You planted a stiff mode, so of course restraints shrink it."**
   The planted direction is swept over all five internal restraint eigenvectors and 20 random internal directions. Recovery is reported against the planted direction's restraint cost. At 2.0 Å and I/σ 3: intensities recover 0.86–0.99 of every direction, refined models 0.28–0.93, with stiff directions lost first (Spearman −0.85). (directions_limited.csv)

2. **"Refined-ensemble PCA would not report a mode that isn't there."**
   Null runs with no planted signal, analysed with the same split-half and PC1-fraction rule, with thresholds fixed from isotropic noise before any planted run. Refined models report a component in 45/45 (1.0 Å) and 41/45 (2.0 Å) null replicates, the shear at I/σ ≤ 10; intensities in 1/45 and 0/45. (weights_*.csv, kind = null; thresholds_*.json)

3. **"Nobody refines with that weight."**
   The restraint weight is swept from 0.1 to 10 times nominal, plus unrestrained, and chosen per noise level by free-intensity log-likelihood. Comparisons are made at that weight, and the best of the six weights is shown too. At 1.0 Å the best weight rescues refinement (≥ 0.93 recovery at every noise level), so there the loss below I/σ 2 follows the weight choice. At 2.0 Å no weight recovers the planted change below I/σ 10 (best 0.26–0.44); intensities recover 0.99, 0.98 and 0.93 at I/σ 5, 3 and 2. Caveat: at 2.0 Å only one reflection is free, so the chosen weight is noisy (0 to 10 across noise levels). (weights_*.csv, wstar_*.json)

4. **"The toy is well determined; proteins are not."**
   A second configuration at 2.0 Å, where atoms 1.5 Å apart are not resolved. Intensity noise rises with resolution (Wilson fall-off, sigma proportional to sqrt(I) plus a floor). (CONFIGS["limited"])

5. **"Judging in coordinates with the true Jacobian favours the data arm."**
   The primary metric is in data space: the fraction of each arm's leading component, mapped to intensity changes by its own forward model, that lies in the subspace of the noiseless planted intensity changes. (ref_data_cos, dat_data_cos)

6. **"The data arm knows the true ground state."**
   Both arms start from the same misspecified reference: a 0.02 Å rms internal offset and a form factor off by 3 Å^2. Refinement fits an overall B per dataset. (REF_OFFSET, REF_DB)

7. **"Refinement failed to converge."**
   Levenberg–Marquardt from the reference, with restarts from perturbed copies when the data misfit per reflection exceeds 2; the best objective is kept.

8. **"The data arm is just unrestrained refinement."**
   Partly true, and reported: where the data determine every coordinate, unrestrained refinement followed by PCA matches the data arm. The difference appears with restraints, and with data that do not determine every coordinate. The data-level series needs neither a restraint model nor an invertible data term.
