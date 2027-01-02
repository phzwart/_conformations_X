## Summary

*Compiled with `latexmk -pdf main.tex`, no errors, no undefined references, 16 pages.*

A first pass over the facts and methods as presented, reading the Method and the appendices against the code that produced the reported numbers. Three findings, all on the Method, all bearing on what a reader would take the held-out numbers to mean. The within-crystal validation split is stated as a tenth of reflections and is in fact a half, scored both ways, which the Results state correctly, so the paper contradicts itself. The series is orthogonal to homogeneous strain by construction and strain is fitted per crystal, so the cell-correlated part of the plasticity is removed before the fields are estimated, which the Method does not say and the Discussion's treatment of cell and conformation invites a reader to ask about. The sentence on basis uncertainty describes a delete-d jackknife over crystal folds entering each crystal's model as extra components, and what the reported fits appear to carry is a per-reflection variance inflation, with no component block at scoring time; that one needs the author's confirmation, since the estimation path was not read end to end.

The constants in the Method were checked against the code and hold: levels at 20, 14.1 and 10 Angstrom, centres within 3 Angstrom of an atom, their number growing as the inverse cube of the smoothing length, 66 plus 135 plus 249 making the 450 warp columns, 16 plus 39 plus 81 making the modifier columns, 31 fitted columns per crystal in the scoring model.

## Action items

- [x] `main.tex:96` **The within-crystal split is a half, not a tenth.** The scoring routine masks reflections by a fair coin and scores each half against coefficients fitted on the other; the counts are about 5365 against 5461. One sentence, and the Results already state it correctly. Commit b6519ea (F1).
- [x] `main.tex:88` **Say that the series is orthogonal to homogeneous strain.** Strain is fitted per crystal and every warp level is projected against it, so the fields carry the non-affine part of the plasticity alone. A reader following the Discussion on cell and conformation will want this stated where the basis is built. Commit 941fd71 (F2).
- [x] `main.tex:94` **Confirm what the reported fits carry for basis uncertainty.** Settled: the word appears in no source file of the analysis, and the uncertainty carried is the posterior covariance from the estimation step. Corrected in three places. Commit 261dd95 (F3).

- [x] `main.tex:41` **Take the five checked values out of the abstract.** Three of them moved during the checking of the previous branch. Commit d304e96 (F4).

## Feedback

### What was checked

The Method's numbered constants, against the basis construction and the scoring routine. The within-crystal and across-crystal validation protocols, against the code that produced every held-out number in the paper. The orthogonalisation of the warp levels against rigid motion and strain. The path by which basis uncertainty reaches the predictive variance.

### What was not checked

The abstract's cosine of 0.28 and its 8.4 null standard deviations, the 0.0058 against 0.0974 Angstrom comparison and its factor of 26, the urea simulation's reported figures, the deposited-model appendix, and the likelihood appendix. The estimation path was read only as far as the covariance that reaches scoring. A second pass should take the abstract and the results figures back to their computations, in the way the rank and R-free numbers were taken back on the previous branch.
