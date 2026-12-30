## Summary

Eight review branches were opened over three days as the multi-crystal series was built, and several of their conclusions are now wrong rather than merely incomplete. This review consolidates the state of the work into one record and marks explicitly which earlier findings it replaces. The single largest correction is that the shared density components, fitted inside the model, were acting as a sink: they absorbed whatever the displacement layers could not explain, so every displacement result was measured after the gain had already been given back. With the density layer removed from the fit, the warp gain nearly doubles and improves all 34 held-out crystals instead of some of them, while random fields of the same rank still add nothing. Two further corrections concern how the work was measured rather than what it found: residual maps had been computed against the series' own fitted common amplitude, which had already absorbed what a map is meant to show, and the four-atom square used for the identifiability argument turns out to be a parallelogram whose exact systematic absences carried most of the apparent sensitivity. Urea in 2D replaces the square and reproduces the result without that assistance. No paper source is changed on this branch; the findings are recorded for the author to act on.

## Action items

- [ ] `general` **Remove the density components from the model and present the maps as the readout.** They act as a sink that cancels displacement gains, and with them gone the stretch-to-warp-4 gain goes from +0.0156 to +0.0291 and from some crystals to all 34 (F1).
- [ ] `general` **Compute every residual map against the atomic model, not the series' fitted common amplitude.** R1 against the fitted common is 2 per cent where R1 against the atomic model is 17 per cent, and sigma_A rails at 0.999 in every shell as a result (F3).
- [ ] `main.tex:55` **Check whether Figure 1's detection claim rests on the square's systematic absences.** The restraint half of the figure stands; the half where maps call the planted shear in 18 of 20 replicates uses a geometry in which exact zeros carried 86 per cent of the leading component's power in the related nuisance test (F4).
- [ ] `general` **Replace the four-atom square with urea for identifiability.** Planar, no absences, generic placement, and it recovers two planted modes with the sensitivity coming from ensemble aggregation, which is the argument the Mac1 series itself makes (F5).
- [ ] `general` **Withdraw the reading that the fourth warp level is real but redundant.** It was judged with the sink present, which made the four-level fields the least torsional of the three sets measured (F2).
- [ ] `general` **Do not conclude from localisation before rotating the components.** Orthogonality is not localisation; a delocalised component can be a mixture of local features (F6).
- [ ] `general` **State the displacement-scale gap in the text.** The fields move atoms 0.0086 A rms where the authors' refined models differ by 0.0974 A at the median, a factor of 17 to 32 at every quantile (F14).
- [ ] `general` **Report the ligand work as a pilot, not a detection method.** One of eight ligand crystals is found, and the global residual test dilutes a local signal across the whole reflection list (F10).
- [ ] `general` **Do not cite the Mac1 flip search as evidence of absence.** The criterion has never been calibrated, and the toy built to calibrate it has no discriminating power (F13).
- [ ] `general` **State that a static double conformation is invisible to the components.** The loading's correlation with a constant occupancy ratio is exactly zero however large the feature (F9).
- [ ] `general` **Recommend phasing at the mean occupancy where two states are present.** The half-and-half model gives the purest component and the best conditioning, and single-state models can give nearly orthogonal components (F8).
- [ ] `general` **Use the permuted-crystal null for spectra, not the row sign flip.** The latter is an orthogonal transformation and leaves singular values unchanged (F7).

## Feedback

### What the sink was, and why it mattered everywhere

The per-crystal model carried shared density components with per-crystal amplitudes. Because those components are flexible and are fitted jointly, they absorb whatever the displacement layers leave behind, and the total held-out score is roughly conserved whatever the displacement basis does. Two experiments had already been measured against that conserved total and both read as failures: the fourth warp level, and a set of displacement directions taken from the authors' own refined models. In each case the displacement layers improved and the density layer gave the improvement back. The pattern was visible twice before it was recognised, and the diagnostic that settles it is that the density-alone row moves when the displacement block changes, which it should not if the two were independent.

Removing the layer is not a scoring change. The density components are fitted, so the warp fields themselves were shaped in their presence; the fields had to be refitted, not rescored. Once refitted, every layer helps: rigid 34 of 34, stretch 33 of 34, warp 1 34 of 34, and the four warp levels together +0.0291 against a random control of -0.0002.

### Two measurement faults, both mine, and what they invalidate

The first is the map reference. The quantity the series calls the common structure is the EM posterior common amplitude, fitted to the same 34 crystals; it is not the atomic model's structure factor and differs from it by 19 per cent in amplitude. Residual maps formed against it are observed-minus-its-own-average, and the R1 of 2 per cent shows how little is left. Every map result computed that way is uninterpretable, including the flat mean map and the delocalised components that were read as evidence about solvent and scaling.

The second is the spectrum null. Flipping the sign of each reflection row is an orthogonal transformation of the crystal-by-reflection matrix, so the singular values are mathematically unchanged; a ratio of exactly 1.00 for every component is the signature of the mistake rather than a result. The same flip is valid for real-space map power, where it genuinely randomises phases, and conflating the two uses produced a confident and wrong statement that the shared structure was noise. Against a permuted-crystal null the leading component stands at 2.30 times the null and seven components clear it.

### The square, and why urea replaces it

Four points at the corners of a parallelogram are a two-by-two patch of a lattice, so the arrangement is itself a pseudo-translation and a third of the reflections cancel exactly. Any motion breaks that cancellation and turns an exact zero into something finite, which is the largest relative change available anywhere in a diffraction pattern. In the nuisance extension this mechanism carried 86 per cent of the leading component's power, and the reported sensitivity limit of 0.002 A was an artefact of it. A protein has no exact absences, so the limit does not transfer.

Urea has the properties the square lacked: planar, so a 2D treatment is faithful; not a parallelogram and not centrosymmetric, so no absences and no pinned phases; and placed in an oblique cell at a generic orientation so that its own mirror is shared with no lattice direction. With that geometry the recovery survives, the top three reflections hold 0.306 of the leading power rather than 0.860, and what remains is ensemble aggregation across 120 crystals. That is the same argument the Mac1 series makes, which is why this version belongs in the paper and the square's version does not.

One methodological note from the same work: the test proposed for the symmetry gate, correlating |F| with its image under each candidate operation, has no power at four atoms. A null of 200 mirrors at random angles reaches a 95th percentile of 0.953 and a maximum of 1.000, because a four-atom transform is smooth enough to correlate with almost any reflection of itself. The gate rests on lattice compatibility instead, which is unambiguous. Running the null is what revealed that the test was empty.

### What the series can and cannot see

Three limits are now measured rather than asserted. A double conformation present at the same ratio in every crystal produces no component at all, whatever its size; only a varying ratio is visible, and detection dies when the spread of the ratio falls below about 0.06. Where two states are present and only one is modelled, the choice of state changes the recovered component and not merely the mean map, because a wrong model distorts the per-crystal scale, B and solvent in a way that mean-centring does not remove. And the fields describe a small, smooth, collective part of the difference between crystals: 0.0086 A against 0.0974 A at the median, a shortfall at every quantile rather than only in the tail. Linearisation is not the cause, since at B near 30 the atom's density width is about 0.62 A.

Against that, the evidence that the fields are motion rather than fitting artefact is independent of the prediction score: about three quarters of each field's displacement lies in the torsional subspace, against an analytic null of 0.2017 and a random control at 0.2091.

### What is open

The ligand work stands as a pilot that confirms the absence of sensitivity: one crystal of eight is detected, and it is the one with the highest occupancy. The local version of that test, scoring residual density at each ligand's known site rather than its total power, has not been run and is the version that could work. The flip criterion remains uncalibrated. The rotation of the significant map components toward spatial sparsity, which F6 calls for, has not been run, and until it is, nothing should be concluded from the components' lack of localisation.

The paper compiled: not compiled. No paper source was changed on this branch, so nothing was built.
