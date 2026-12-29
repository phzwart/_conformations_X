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

## Feedback
### What carries over from the earlier fit
The leading warps place the crystals as the earlier modes did, although frame, prior and basis are new.
- [ ] `general` **Low-occupancy ligands.** The frozen series leaves the ligand as the strongest feature in eight of eight crystals (F17, `low_occupancy.md`).
- [ ] `general` **Crystals PanDDA called empty.** Three outcomes: 7 quiet and inside, 13 outside on cell alone, 2 carrying their own compound (F18, `pandda_negative.md`).
- [ ] `general` **Mixed native and ligand series.** Shared warp keeps the native directions but measures cell; no ligand signature, no density clusters (F19, `mixed_series.md`).
- [ ] `general` **The warp's first field is the cell.** Fit it as a driven directional stretch, amplitude from the measured cell (F20, `strain_driven.md`).
