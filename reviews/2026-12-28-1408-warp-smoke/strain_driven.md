# The cell follows from the geometry: the warp as a driven directional stretch

28 December 2026. Put by the author against the suggestion of regressing the cell out: "The cell parameters are directly determined by the geometry of the molecule, not the other way around. It should be a directional stretching that we fit perhaps."

## Why regressing the cell out was the wrong move

The cell is not a nuisance variable acting on the molecule. The packing and the molecule's own shape set the cell. Taking the cell out of the warp numbers therefore removes part of the deformation the series is meant to describe.

## The molecule does follow the lattice

Measured on the authors' own per-crystal refined models, with none of our fit involved. Spread of the contents about their centroid, against the cell, over 62 crystals.

| | Slope | r |
|---|---|---|
| contents along c against cell c | +0.45 | +0.94 |
| one molecule alone, along c against cell c | +0.23 | +0.83 |
| contents across a and b against cell a | +0.58 | +0.64 |

So about a quarter of the lattice strain along c is taken up inside a single molecule, and about half of the whole-contents effect is the two molecules moving apart. Cell c runs 38.62 to 39.65 Å, the spread of the contents along c 9.669 to 9.791 Å.

## The first warp field is already that stretch

Per-crystal warp numbers regressed on the measured lattice strain alone, one crystal left out each time.

| Number | R-squared from the measured cell |
|---|---|
| warp 1 | 0.91 |
| warp 2 | -0.11 |
| warp 3 | -0.13 |
| B field 1 | 0.72 |
| rigid and stretch, mean over 24 | 0.35 |

Warp 1 carries almost no information that the cell does not already give. Warp 2 and 3 carry none of the cell, so they were never confounded.

## What to fit instead

A driven directional stretch: one field for each independent lattice strain (tetragonal here, so two), whose per-crystal amplitude is read from the measured cell rather than fitted. The shape of the response is shared and fitted over all crystals; the amplitude is an input.

- One free number per crystal goes away, and with it the dominant confound, from the model rather than from the statistics.
- The series would carry outside the cell range it was trained on, which is what put 13 of the 20 PanDDA-negative crystals outside the manifold.
- What stays in the warp is then crystal-specific by construction.

The further step the author's framing points to is to predict the strain rather than read it, which needs a contact or energy term. The driven version is the useful intermediate.

## A fault in this analysis, not in the fit

Recovering the strain tensor from our fitted coefficients (`code/strain.py`) gave the molecule taking up -0.58 of the lattice strain along c at r -0.95: opposite in sign to the direct measurement above and over twice its size. One of the frame or sign conventions between the field basis, the placement rotation and the structure-factor derivative is wrong in that readout. The number is not used. The R-squared table above does not depend on it, being a regression of fitted warp numbers on measured cell parameters.

## What it does not fix

With the strain-driven part removed, ligand against soaked on the warp gives T-squared 3.03, p 0.443. Making the model right about the cell does not by itself bring out a ligand signature in these 8 crystals.
