## Summary
This branch holds a note, `note.md`, on the displacement part of the series. It records the author's decisions of 28 December: stretch and warp in internal coordinates of the molecule, all strain molecular, and the warp as a restraint-free series that is integrated out of the likelihood, carried by a Gaussian process on Sobol points with one vector per point. The equations are a proposal built on those decisions. They were checked on synthetic data with `checks.py`. The note refers to the appendices on `review/2026-12-27-2235-warp-theory` at commit fceecce. No paper source changed, and nothing was compiled.

## Action items
- [ ] `general` **Integrate the warp out of the likelihood of each crystal.** Shared modes now rest on best values that their prior has smoothed (F1).
- [ ] `general` **Write stretch and warp in the frame of the molecule.** The fields then keep their meaning across small changes of cell (F2).
- [ ] `general` **Replace the warp columns by shared fields on Sobol points.** The components can be inspected one by one (F3).
- [ ] `general` **Show the difference map after each layer.** Density is in the series from the start, by the author's decision, and the claim needs shift, cell, stretch and warp separated (F5).
- [ ] `general` **Report spread over draws, ambiguity and sampling variation apart.** Draws of the points can agree on a wrong field (F4).
- [ ] `general` **Run the four-atom test first.** The integral can be computed exactly there.
- [ ] `general` **Revise the appendix "Displacement fields and local frames" once the note is agreed.** Its text on strain and lattice differs from the author's position.

## Feedback
### Strain and the cell
The author's position is that strain builds up in the molecule and the lattice follows. The note adopts it: the cell has no term in the model. It adds that a molecule turning in its packing also changes the cell, so disagreement between cell and stretch has more than one reading.

### Restraint-free
The basis uses distances between known atoms only. The smoothing length, the number of points and the number of components remain choices, and the note asks for results at several values.

### Limits of the checks
They cover the algebra. The Laplace approximation on real intensities is untested.
