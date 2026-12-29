# One model, 34 crystals: Tweedie and Stein maps, and is there a partition?

28 December 2026. Asked by the author: compute gradient, Tweedie and Stein maps per crystal from the model we have, "and then look at those and see if there's anything common"; then find out "if there's a natural partition within the crystals", because "the harmonic expansion around a single mode might not be the best".

## Maps

Gradient, Tweedie (posterior difference) and Stein coefficients come from the intensities with `posterior_moments` and `stein_response` of phridge, 20 to 1.6 Å. All crystals use the same atomic model. Scale and sigma_A are fitted per shell and crystal, on all reflections because no free set was kept apart. Median sigma_A is 0.958 and the median Stein response is 0.45. The Stein maps agree with plain Fo-Fc (r 0.966), as expected for strong data.

## What is common

- **The average.** Pairs of Stein maps correlate at 0.94 to 0.995 (median 0.977). The part common to all 34 holds 97.5% of the power, and it is the error of the atomic model. Gradient and Tweedie maps give 97.8% and 97.6%.
- **Peaks.** 11 peaks of the common map pass 5.5 sd, 8 of them positive. All 11 are above 4 sd in all 34 crystals. The strongest: 4.0 Å from CB of A58 (+6.7), beside Asp A115 (+6.5) and Asp B115 (+6.4), HOH 344 (-6.4), near O of B89 (+6.4), OD2 of Asp A105 (-5.8).
- **Leakage.** The common map explains 4.8% of the deviations of single crystals (a shuffled map 0.06%). The density components correlate with it at 0.08 to 0.13, so it holds at most 2% of them. Model error that leaks in at different strength per crystal is real and small. It does not explain the density layer.
- **Deviations.** Three shared directions stand clear of chance (9.4, 4.2, 2.9 against 1.1), repeat between halves of the reflections (r 0.999 or better) and match the numbers of the fit (cosines 0.93 to 1.00).
- **Measurement patterns.** Neighbouring reflections show no correlation in the density components (r at most 0.04), which speaks against smooth absorption or detector errors. The third component follows the size of F and resolution (13% on held-out reflections), the first two hardly (2% or less).

## Partition

Classical scaling of the distances between the 34 maps, with no fit of coefficients (`results/mac1_crystal_map.png`).

- **Two crystals stand apart.** P0102 and P0113 lie 6.7 and 6.0 spreads from the other 32, and their deviation maps agree with each other (r 0.84; a typical pair -0.04). They differ at A3 to A6 most of all, then at B133 to B134, B99 to B106, and in the waters around A3 and A4.
- **The other 32 are one continuous spread.** The first direction is flat and has no gap (p 0.46). It is flatter than a normal hump (p 0.003) and fits an even spread (p 0.25). It follows cell length c (rank r 0.71) and is strongest at B103 to B106, B1, B7, B8 and B67. Two groups along it are not supported (p 0.053 with one direction, 0.113 with two). With three directions p is 0.003, but the split falls in the middle of the spread.

## Is a straight expansion enough?

Share of the deviation predicted for left-out crystals, numbers from one half of the reflections, tested on the other.

| 32 crystals, numbers per crystal | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| One centre, one expansion | -0.07 | 0.23 | 0.29 | 0.34 | 0.38 |
| Two centres, shared directions | 0.07 | 0.22 | 0.27 | 0.33 | 0.34 |
| Two centres, each its own expansion | 0.12 | 0.23 | 0.26 | 0.31 | 0.33 |

Two centres help only when a crystal gets no number of its own. Squares and products of the numbers do not improve the prediction of left-out crystals (34 crystals, 3 numbers: 0.42 straight, 0.39 curved). A bend in the data is not supported (p 0.63, 0.21, 0.05 for 1, 2 and 3 numbers).

## Limits

34 crystals give little power to tell a flat spread from two broad groups. UMAP was not used, since with 34 points it can draw clusters from an even cloud.
