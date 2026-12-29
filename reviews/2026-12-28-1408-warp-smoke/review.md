## Summary
A smoke run of the approach in the note on `review/2026-12-28-1315-internal-warp`, on 34 Mac1 crystals at 2.5 A with three levels of Sobol points. The machinery works: derivatives agree with finite differences, and two shared warp fields predict crystals left out. The recorded cells make the prediction worse, and density remains the largest layer. Details are in `smoke.md`. No paper source changed.

## Action items
- [ ] `general` **Decide how the cell enters.** The recorded cell lowers the prediction in 30 of 34 crystals (F1).
- [x] `general` **Raise the number of Sobol points.** With 2.5 points per length two draws agree (F2, `low_rank.md`).
- [ ] `general` **Adjust the claim on shifts, cell and warp.** Movement is a quarter of the gain here (F3).
- [ ] `general` **Run the four-atom test.** Set aside for this run at the author's request.
- [ ] `general` **Find out what the density layer is.** It predicts held-out crystals, and its map does not look like a change in atoms (F8, `solvent.md`).
- [ ] `general` **Twin fraction set aside.** The author assumes no twinning for now (F10).
- [ ] `general` **Model alternate conformations in the reference.** None are present, and six side chains need them (F12, `waters_altlocs.md`).
- [ ] `general` **Restrict the claim for the B fields.** They predict to about 1.9 A (F9).
- [ ] `general` **Decide on P0102 and P0113.** They are a separate state and shape the second field of the series (F14, `crystal_maps.md`).
- [x] `general` **DMSO-only statement confirmed.** All 34 are listed as such in the authors' table (F16, `second_state.md`).

- [ ] `general` **Judge a localized term by a local statistic.** A sparse per-crystal residual finds none of eight known ligands when scored by held-out sum of squares, though the Stein maps find all eight (F24, `local_statistic.md`).
- [ ] `general` **Report the apo floor as the specificity control.** No apo crystal retains localized density that survives a held-out test, mean -0.076% over 34 (F23, `apo_floor.md`).
- [ ] `general` **Give the measured reason for stopping at three warp levels.** A fourth level at 7.07 A improves the displacement layers and leaves the complete model no better (F25, `warp_levels.md`).
- [ ] `general` **State the null a per-residue angle sweep forces.** Twelve of twelve candidate residues appear to stand out at 3.2 to 4.8 sd against a null whose 95th percentile is 4.8 sd (F21, `rotamer_grid.md`).
- [ ] `general` **Record the ensemble-mean design error.** Shared alternate states refined into the mean residual recover none of the authors' built geometry, the closest 72 degrees away in chi (F22, `rotamer_library.md`).

## Feedback
### What carries over from the earlier fit
The leading warps place the crystals as the earlier modes did, although frame, prior and basis are new.
- [ ] `general` **Low-occupancy ligands.** The frozen series leaves the ligand as the strongest feature in eight of eight crystals (F17, `low_occupancy.md`).
- [ ] `general` **Crystals PanDDA called empty.** Three outcomes: 7 quiet and inside, 13 outside on cell alone, 2 carrying their own compound (F18, `pandda_negative.md`).
- [ ] `general` **Mixed native and ligand series.** Shared warp keeps the native directions but measures cell; no ligand signature, no density clusters (F19, `mixed_series.md`).
- [ ] `general` **The warp's first field is the cell.** Fit it as a driven directional stretch, amplitude from the measured cell (F20, `strain_driven.md`).

### Local change: three attempts, and what separates them

Three ways of reading local conformational change out of the residual were tried in one session and all three were set aside. A blind chi sweep (F21) cannot clear the null that the size of its own search forces. A rotamer library with real-space refinement (F22) narrows the search to 1411 real states over 280 side chains, yet recovers none of the geometry the authors built, because shared states refined into the ensemble mean are refined into the one place a varying occupancy is suppressed. A sparse per-crystal residual (F23, F24) never invents density and never finds a ligand.

What separates the attempts that worked from those that did not is the statistic rather than the model. Density at a position, measured against the spread of that same position across the apo ensemble, found all eight low-occupancy ligands and both of the two features in the crystals PanDDA called empty. A global held-out sum of squares finds nothing, because a feature confined to a few cubic angstroms sits two orders of magnitude below the quantity it would have to move.

The per-crystal sparse map may still be the right representation of what a ligand or an unmodelled alternate adds. It needs a local test.

### What the warp can and cannot reach

The finest smoothing length is 10 A and the Sobol points at that level sit about 4 A apart, so a loop or a sub-domain can turn under the field while a single side chain cannot: local rotation enters as the antisymmetric part of the field's gradient, distinct from the global rigid rotation and the uniform stretch because it varies across the molecule. A fourth level at 7.07 A is well determined and not noise, and the complete model is no better for it (F25). So local conformational change was never going to come out of the warp, whatever its length scale, which is the argument for a separate term carrying it.
