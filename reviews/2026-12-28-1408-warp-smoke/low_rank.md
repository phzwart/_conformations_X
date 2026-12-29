# Low-rank warp, Mac1 at 2.5 Å

28 December 2026. Two directions from the author: at least 2 to 2.5 Sobol points across each smoothing length, and a warp of low rank. 34 crystals, common cell, three density components from the start.

## Model

The warp of a crystal is a sum of four shared fields, each multiplied by one number for that crystal:

$$
w_n(x) = \sum_{k=1}^{4} \alpha_{nk}\, \phi_k(x)
$$

No free warp per crystal remains. The fields carry a Gaussian prior with one variance per level, estimated from the data. The numbers and the stretch are integrated out per crystal in Laplace form, and the fields are updated with their own uncertainty.

## Sobol points

With 2.5 points per length the levels at 20, 14 and 10 Å hold 59, 166 and 468 points per molecule. Each level is reduced to its leading directions (singular values above 0.2 of the largest), which gives 222 to 228 directions per molecule. Two draws then give the same prior (agreement 1.000), where the earlier density gave 0.35 to 0.80. The cutoff matters: with a low one, a finer level depends on negligible remainders of the coarser level, and the draws disagree again.

## Results

Mean gain per reflection on held-out crystals, six splits.

| Layer | Gain | Improved |
|---|---|---|
| Rigid motion, over scale and B | 0.0473 | 34/34 |
| Stretch | 0.0220 | 33/34 |
| Shared field 1 | 0.0068 | 28/34 |
| Shared field 2 | 0.0057 | 32/34 |
| Shared field 3 | 0.0023 | 31/34 |
| Shared field 4 | 0.0009 | 24/34 |
| Four random smooth fields instead | 0.0000 | 16/34 |
| Density, on top of all movement | 0.2434 | 34/34 |

- **Sobol draws.** Two draws give the same four fields (overlap 1.0000).
- **Crystal splits.** Overlap with the full fit 0.86 to 0.97 for the first two fields, 0.72 to 0.92 for all four. Random smooth planes give 0.01 to 0.02.
- **Against the free warp per crystal.** With density, the low-rank model predicts better in 31 of 34 crystals (mean 0.012); without density in 22 of 34 (0.003).
- **Sizes.** 0.0060, 0.0044, 0.0029 and 0.0019 Å rms.
- **Movement and density.** Movement is 0.085 of 0.328, a quarter when counted first. Without movement, density alone gains 0.188. The numbers of density and warp order the crystals alike (1.00, 1.00, 0.98).
- **Where.** For the four fields together, residues A3 and A4 pass the limit for searching all residues; singly, A28 in field 4 does, and B42 in field 3 is at the limit. The size follows the B factor (rank r 0.70, random 0.49). Of the published loops, Ile131 in molecule B has p = 0.015 and Lys102 in B 0.07, uncorrected.
- **Crystals.** P0102 and P0113 dominate field 2, P0091 field 3 and P0100 field 4. Field 1 follows cell length c (r = -0.69).

## Limits

The splits were run on one draw. The fourth field adds little and rests on few crystals; three fields are supported. The cutoff of 0.2 was chosen from the agreement of the prior between draws, before the fit.
