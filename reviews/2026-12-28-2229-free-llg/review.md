## Summary
The free log-likelihood of the first-order fit was measured layer by layer on Mac1, first on the 34 DMSO crystals, then on 32 without P0102 and P0113. All layers together lower the free score in every crystal. The warp alone gains 4.3 per crystal and is not clear of zero with 510 free reflections. The three warp numbers per crystal agree with those derived from the authors' own refined models. One shared structure was refined on the pooled intensities of the 32 crystals (R free 0.200 to 0.193). The paper was not edited.

## Action items
- [ ] `general` **Rotate the free set over all reflections before claiming the warp on free data.** Its interval spans zero with 510 reflections.
- [ ] `general` **State how the free score is formed.** It uses the other crystals' measurements of the same free reflection; the usual score from the model alone gains almost nothing.
- [ ] `general` **Call the field fit first order, not refinement.** The atomic model stays fixed.
- [ ] `general` **Keep the claim on restraints creating motion to the four atoms.** At 1.05 Å the separately restrained models show the same warps as the fit without restraints.
- [ ] `general` **Settle warp 1 with the strain-driven stretch of review 2026-12-28-1408-warp-smoke (F20).** It follows the cell.

## Feedback
### Numbers and method
`free_llg.md`.

### What is in the folder
- `code/`: the scripts as run. `structure.py` refines the shared structure. `mac`, `iw`, `lr`, `bf`, `mw` hold the field fit (copied from review 2026-12-28-1408-warp-smoke; `mac` and `iw` changed to leave out free reflections and to take the structure, run folder and number of crystals as input). `drive` and `deriv` run it, `fields.sh` runs both structures, `freell` gives the free scores. The other files hold the analysis cells in order. Paths are those of the session machine and need changing elsewhere. They need phridge at 9fe781b, cctbx, gemmi and geostd.
- The scores on 34 crystals came from the same `freell.py` with a longer list of random controls.
- `models/`: the refined shared structure, and the fitted fields and numbers per crystal of four fits (`numpy.load`). `warp_on_atoms_A` times a crystal's row of `al` gives its displacements in Å; `lnB_on_atoms` times `be` gives the change in ln B; `hkl` indexes the reflections, and `z` and `T` follow the rows where `used` is true.
- `results/`: tables, figure, run logs, and the free log-likelihood of every free reflection and crystal.
- Left out for size: per-crystal derivatives (about 2 GB) and pooled intensities (6 MB). The scripts make both again from Zenodo 6974665.

### Compilation
Not compiled: no change to the paper.
