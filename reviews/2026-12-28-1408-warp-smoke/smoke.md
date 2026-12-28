# Smoke run of the new approach on Mac1

28 December 2026. Setting asked for by the author: 34 crystals, data to 2.5 Å (10 830 reflections), one to three levels of Sobol points. Follows `note.md` on `review/2026-12-28-1315-internal-warp` (0e48bb6). The paper is untouched.

## What was run

- Three levels, 20, 14 and 10 Å, with two points per cubed length inside each molecule: 6, 17 and 47 points. Each level is orthogonal to rigid motion, stretch and the coarser levels. One vector per point, all atoms moved, no restraints.
- Fields in the frame of each molecule; derivatives per crystal, in its own cell and pose. They agree with finite differences (slope 0.9995 to 1.0015, correlation above 0.9997).
- Stretch and warp are integrated per crystal in Laplace form, and their variances estimated with that uncertainty: one per level, plus two shared fields. The coupling to the common structure and the density is approximate: each is updated with the uncertainty of the other added to the errors.
- Three density components from the start, orthogonal to displacement.
- Six splits of the crystals, two draws of the Sobol points. Intensity likelihood throughout. Coefficients of a held-out crystal come from half of its reflections, the score from the other half.

## Results

Gain per reflection on held-out crystals, mean, and number of crystals improved.

| Layer | Recorded cells, draw 0 | Recorded cells, draw 1 | Common cell, draw 0 |
|---|---|---|---|
| Rigid motion in a common cell, over scale and B | 0.0434 (34) | 0.0434 (34) | 0.0471 (34) |
| Recorded cell in place of the common one | -0.0761 (4) | -0.0775 (4) | |
| Stretch | 0.0543 (34) | 0.0548 (34) | 0.0221 (33) |
| Warp, no shared fields | 0.0031 (34) | 0.0031 (32) | 0.0036 (33) |
| Two shared warp fields | 0.0088 (32) | 0.0085 (34) | 0.0073 (32) |
| Two random shared fields instead | 0.0000 (11) | -0.0001 (9) | -0.0001 (16) |
| Density | 0.2171 (34) | 0.2153 (34) | 0.2337 (34) |

1. **The warp holds up.** Two shared fields predict crystals left out, and random fields do not. Sizes 0.006 and 0.005 Å rms. Over the splits the shared plane overlaps with the full fit by 0.92 to 0.98 (draw 0) and 0.89 to 0.97 (draw 1).
2. **The draws agree in what they predict and only partly in the field.** The shared planes overlap by 0.81, and the fitted warps differ by 45% of their size. By section 6 of the note, more points per level are needed before the ambiguity can be read.
3. **The recorded cell hurts.** With a rigid molecule in each recorded cell the prediction falls in 30 of 34 crystals. The largest losses are in crystals with the smallest and largest a (88.60, 88.84 to 88.88 Å). The stretch then repairs it by following a and b with slopes of 0.90 to 1.00, and c with 0.50 to 0.53. After stretch, warp and density, the fit that starts from a common cell is still better in 33 of 34 crystals (mean 0.052).
4. **Density stays the largest layer.** From a common cell, movement gains 0.080 of 0.314, a quarter, when it is counted first. Density and warp order the crystals alike (principal cosines 0.99 and 0.99).

## Reading of point 3

Either everything in the crystal, solvent included, scales with the lattice along a and b, or the recorded lengths carry errors of this size. These data cannot tell the two apart. In both cases a rigid molecule in the recorded cell is a poor starting point for this series.

## Where it sits

**Warp.** Size of the two shared fields per residue, against 2000 random planes with the same variance per level. No residue and no window of five passes the 5% limit for searching the whole asymmetric unit (largest residue p = 0.10). The largest values are at the chain ends, B70 to B72, B90 and B101 to B103. The size follows the model B factor (rank r 0.61, random 0.33, p = 0.001), and packing contacts explain nothing beyond random (0.29 against 0.27). Of the ADP-ribose site, the phosphate loop and the glycine loop, none stands out in either molecule.

**Density.** Power of the three components per residue, against 200 maps with random signs. Residues above the search limit, common cell: A3, A4, A105, B99, B100, B103 to B106, B132, B133. The recorded-cell fit gives nine of its eleven residues within the same stretches. The ADP-ribose site as a whole is at or below random (0.85 and 0.94 of the mean).

**Against published flexibility.** Room-temperature work across crystal forms names three variable loops: Lys102, Ile131 and Phe156 (Correy et al. 2022, doi:10.1126/sciadv.abo5083, read in the preprint version). Windows of seven residues around them were tested.

| Loop | Density, molecule A | Density, molecule B | Warp, molecule B |
|---|---|---|---|
| Lys102, 99-105 | 1.16 (p 0.010) | 1.77 (p < 0.005) | 1.54 (p 0.06) |
| Ile131, 128-134 | 0.85 (p 1.0) | 1.35 (p < 0.005) | 1.17 (p 0.12) |
| Phe156, 154-160 | 1.02 (p 0.31) | 1.03 (p 0.24) | 1.15 (p 0.16) |

The density part finds two of the three loops in molecule B. The Phe156 loop is silent in both molecules. The warp has at most a weak preference for the loops in B (three together, p = 0.03, one of twelve tests).

## Limits

- The variances of the 14 and 10 Å levels hardly moved from their starting value, so the data at 2.5 Å may not determine them.
- Two shared fields and three density components were set in advance.
- Starting poses come from the deposited refinements, which used all reflections.
- Two trial runs were stopped and discarded: the shared fields first converged too slowly, then were shrunk by a prior that was too strong for 34 crystals.
- The four-atom test of the note has not been run.
