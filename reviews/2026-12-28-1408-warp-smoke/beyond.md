# Data beyond 2.5 Å, and how complete the model is

28 December 2026. Asked by the author: "use the field we generated and see if we can explain data beyond 2.5 that we didn't use", and "How complete is our model?"

## Test

There are 29 909 reflections between 2.5 and 1.6 Å, none of them used in the fit (10 830 reflections, 20 to 2.5 Å). The fields are frozen as fitted on the other crystals. The numbers of a left-out crystal come from its data to 2.5 Å.

Beyond 2.5 Å, every layer gets the same free terms: scale per shell, overall B, a B-proportional term, an axial term and the error per shell. They are fitted on half of the unseen reflections and scored on the other half. The common structure beyond 2.5 Å is the average of the other crystals, with no movement correction. The edge of the bulk solvent is left out here, and the ordered waters ride as before.

Derivatives agree with those of the fit to 3 in 10 million.

## Movement and B

Mean gain per reflection, 34 left-out crystals.

| Layer | Gain beyond 2.5 Å | Improved |
|---|---|---|
| Rigid motion | 0.0555 | 34/34 |
| Stretch | 0.0267 | 34/34 |
| Three warp fields | 0.0093 | 31/34 |
| Three random warp fields | 0.0001 | 20/34 |
| Difference in B between the molecules | 0.0013 | 19/34 |
| Three B fields | 0.0024 | 20/34 |
| Three random B fields | 0.0011 | 19/34 |

The size of the predicted changes was then fitted to the unseen data, where 1 means that the size is right. Weighted means: rigid motion and stretch 0.89, warp 0.70, B field 0.54. All three are positive in 34 of 34 crystals.

The B fields help from 2.5 to about 1.9 Å (0.009 to 0.005 per shell) and hurt in the last shell (-0.007). They are not supported beyond about 1.9 Å.

## Density

A density component has no value beyond 2.5 Å by itself. It was built there from the other crystals, using the numbers they got from data to 2.5 Å, and tested on the left-out crystal with that crystal's own number.

The gain is 0.216 (34/34). With the numbers shuffled over the crystals it is -0.007 (14/34) and 0.001 (23/34). One shell of one split (1.74 to 1.69 Å, split 3) failed numerically and is left out of these three figures. With it the gain is 0.179 (34/34).

## What the shared pattern is

- **Map to 1.6 Å.** Power per volume over fifteen component maps (three from each of five splits): protein 1.05 to 1.23, waters 1.24 to 1.83, bulk solvent 0.82 to 0.92. Noise gives 1.0 everywhere, and atoms that shift by themselves give 2.84 in the protein. At 2.5 Å the protein was at 0.91 to 0.96. The pattern is therefore partly density, on protein and waters, with a large even part.
- **Residues.** A105, B105, A103, B2 and B5 exceed the largest value in 12 noise maps. The Ile131 loop does not pass this limit here (B132, 4.8 against 6.7).
- **Twinning.** The twin law is k,h,-l. Regression of the common intensities on the atomic model and its twin mate gives a mean fraction of 2.9% to 2.5 Å and 3.6% beyond. The Yeates H statistic, taken relative to the atomic model (0.488 against 0.498, and 0.485 against 0.493), gives about 1%. The mean fraction is therefore 1 to 3%, and it is not settled that it differs from zero. It varies between crystals by 0.2% and follows the third density number (r 0.81 to 2.5 Å, 0.89 beyond). The best mix of the three components correlates with the twin pattern at 0.20 to 0.31, so twinning is a small part.

## How complete the model is

Share of the variance between crystals that is explained, measurement error taken out, pooled over 34 crystals.

| Model | To 2.5 Å, fitted | 2.5 to 1.6 Å, predicted |
|---|---|---|
| Rigid motion | 0.15 | 0.16 |
| and stretch | 0.19 | 0.20 |
| and warp | 0.24 | 0.23 |
| and B field | 0.27 | 0.23 |
| and density | 0.56 | 0.58 |

- After scaling, a typical crystal differs from the common structure by 2.4% of the rms amplitude to 2.5 Å and by 3.5% beyond. The measurement error is 0.9% and 1.3%.
- With all layers, 1.5% and 2.2% remain.
- The common structure is an average of the data. The atomic reference model differs from it by R 0.17 to 2.5 Å and 0.18 beyond, far more than the crystals differ from each other.

## Limits

One Sobol draw. The density entry beyond 2.5 Å uses the other crystals' data there, so it tests whether the pattern persists. The movement and B entries use no data beyond 2.5 Å for their size or shape.
