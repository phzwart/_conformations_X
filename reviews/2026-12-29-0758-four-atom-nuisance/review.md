## Summary
The outline marks one clean test as still to run: four atoms with varying cells, to show that free analysis absorbs every kind of change while a displacement basis does not. It is run here, with a cell of its own per crystal, a molecular stretch coupled to that cell, scale, overall B, solvent and noise. An unrestricted principal-component analysis of the data recovers the overall B and not the planted motion; a projection onto the directions reachable by moving the reference's atoms recovers the motion almost exactly. The boundary of that separation is mapped in both directions, and the case the basis cannot reach is included.

## Action items
- [ ] `general` **State the basis as an identifiability device.** It separates motion from scale, B, cell and solvent where unrestricted analysis of the same data returns the nuisance (F1, `four_atom_nuisance.md`).
- [ ] `general` **Publish the boundary, not the favourable point.** Recovery degrades at a planted motion of 0.008 A and fails at 0.004, and tolerates a cell spread to 0.060 (F2).
- [ ] `general` **State the out-of-basis limitation.** A displacement orthogonal to the basis is recovered at r 0.085 and nothing in the fit reports it (F2).
- [ ] `general` **Note where the real signal sits.** Mac1's field displacement of 0.0086 A rms falls at the degrading edge of this test, with the reflection count as the caveat (F2).

## Feedback

### What the test settles
The basis was open to the charge of being a prior imposed before estimating, which would make everything measured inside it circular. The charge does not hold: on data where the truth is known and the nuisances are those of real crystals, the unrestricted analysis returns the overall B and the restricted one returns the motion. The basis buys identifiability, and that is a different and stronger justification than describing the deformation well.

### What it does not settle
A motion the basis cannot represent stays invisible, and the fit gives no sign of it. That is the price of the identifiability and it is the honest limitation to state, the more so because three attempts at local conformational change in the companion review all failed. It also places Mac1's own measured displacement near the edge of the separable range, which is a boundary to report rather than a result to assert past.
