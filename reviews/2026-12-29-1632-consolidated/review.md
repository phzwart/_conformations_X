## Summary

*Compiled with `latexmk -pdf -g main.tex`, no errors, 12 pages.*

Eight review branches were opened over three days as the multi-crystal series was built, and several of their conclusions are now wrong rather than merely incomplete. This review consolidates the state of the work into one record and marks explicitly which earlier findings it replaces. The single largest correction is that the shared density components, fitted inside the model, were acting as a sink: they absorbed whatever the displacement layers could not explain, so every displacement result was measured after the gain had already been given back. With the density layer removed from the fit, the warp gain nearly doubles and improves all 34 held-out crystals instead of some of them, while random fields of the same rank still add nothing. Two further corrections concern how the work was measured rather than what it found: residual maps had been computed against the series' own fitted common amplitude, which had already absorbed what a map is meant to show, and the four-atom square used for the identifiability argument turns out to be a parallelogram whose exact systematic absences carried most of the apparent sensitivity. Urea in 2D replaces the square and reproduces the result without that assistance. Against those corrections stands the clearest positive result of the session: once the shared fields are removed, a ligand crystal's residual map reads as an ordinary interpretable difference map, with three pocket side chains showing double conformations whose geometry matches named library rotamers to better than an Angstrom, found without the binding site being specified anywhere in the analysis; and the series' own shared components do not account for those features, so the two layers of the model carry different things. No paper source is changed on this branch; the findings are recorded for the author to act on.

## Action items

- [ ] `general` **Report the within-crystal ligand test as the result it is: a negative that strengthens the claim.** Holding each crystal's own ligand in place moves the coefficients nowhere, median distance 20.56 to 22.74 with four crystals each way (Wilcoxon p = 0.383), against a ligand contributing 0.83 to 2.25 per cent of protein scattering. The elevation of those crystals is a structural difference, not unmodelled ligand density (F70).
- [ ] `general` **Quote group medians, not per-crystal distances.** The two reflection halves disagree widely on individual crystals, 17.96 against 31.27 for P1908 and 21.69 against 52.06 for P2385 (F70).
- [ ] `general` **State that the series is defined against a fixed solvent model.** Content that replaces part of the reference cannot be carried as an offset: adding a crystal's own waters exchanges the reference's five hundred-odd waters and collapses the held-out score from 1.9169 to 0.3752 (F72).
- [ ] `general` **Do not read the coefficient distance as a ligand detector.** Crystals soaked without a modelled ligand run further outside the apo envelope than the ligand crystals, median 106.48 against 20.30, because they are not isomorphous: their c edge sits a mean 5.3 apo standard deviations away. Across all 62 the distance tracks the held-out score at r = -0.924, so it measures departure from the reference lattice state (F64).
- [ ] `general` **Correct any description of the ensemble as one breathing mode.** The six per-crystal numbers carry three comparable directions, 34/33/32 per cent, with displacement and order locked together, and the extreme crystals fall into two anti-aligned groups rather than one (F63).
- [ ] `general` **Report amplitude and direction separately wherever a distance is quoted.** They correlate only at r = 0.713: one crystal reaches distance 12.92 on an amplitude below the apo mean, and five exceed the mean amplitude while sitting in the quietest half of the distances (F63).
- [ ] `general` **Do not claim the fields carry no prior.** The basis couples atoms by distance through Gaussian kernels on inducing points, which is a smoothness prior and a relative of an elastic network; what differs from normal-mode refinement is that the modes are not imposed (F69).
- [ ] `general` **Relate the regions to the published Mac1 heterogeneity, naming the non-overlaps.** B99-B107 overlaps the Phe132-Asn99-Lys102 network and the Lys102 loop; B169 and the termini overlap known high-B stretches; Asp22, Phe156, His45, Ile131 and Tyr42 do not appear, which the difference in observable explains (F66).
- [ ] `general` **Recompute both ligand arms from one script before any ligand number is reported.** The stored held-out scores do not regenerate, 1.9173 against 1.9220 for P1908 across five variants, so the matched apo reference has to be rebuilt (F67).
- [ ] `general` **Weight the bulk-solvent mask difference by the ligand's occupancy.** The masker treats any atom with nonzero occupancy as fully present, so the solvent term exceeded the ligand term itself and the arm would have measured pocket desolvation (F68).
- [ ] `general` **Regenerate Figures 3 and 4 with the warp-field label.** The text now says warp field throughout, while both figures still carry "smooth field" baked into the artwork, one occurrence each (F38).
- [ ] `general` **Whiten the Mac1 coefficients by the fit covariance before any component is reported.** The isotropic null is wrong for an unwhitened fit: on the toy it calls two components in a noise-only arm, and the leading one reproduces the softest eigenvector of the fit's own normal matrix at cosine 0.996. The 954-column fit has far worse conditioning and has never been tested on this point (F37).
- [x] `main.tex:55` **Rebuild Figure 1 on p-values, with both arms in every panel.** Four panels from one simulation; the counts and principal cosines become Monte-Carlo p-values. Commit be6f5c7 (F35).
- [ ] `general` **State the figure's result as the stronger claim.** Restrained refinement is significant in both arms, its two leading directions agreeing with each other at cosine 0.999 and standing at 0.01 or below from the planted motion, so it returns the same wrong answer whether or not a motion is present (F36).
- [ ] `general` **Add the whitening to the appendix as part of the component test.** (F37)
- [ ] `general` **Use the agreement of the two independent estimators as an internal check.** The map gradient and the warp field recover the planted motion at cosine 0.973 and 0.998 and agree with each other at 0.960, sharing no machinery (F38).
- [ ] `general` **Put the interpretable residual maps in the paper: three pocket side chains in a double conformation, matched to named library rotamers.** Ile131, Phe132 and Phe156 each show density leaving a modelled atom and appearing where a library rotamer would place one, within 0.5 to 0.9 A, in a crystal whose deposited model carries no alternates (F15).
- [ ] `general` **State that the shared components do not explain those features.** They take 18.3 per cent of the map's power and a tenth to a third of each lobe, and the lobes sharpen when the background is removed, so collective deformation and crystal-specific conformational change separate cleanly (F16).
- [ ] `general` **Run the native null for the rotamer coincidence before either of the above goes in.** Three matches under 1 A out of fourteen positive peaks has no reference until the identical test is applied to a crystal where there should be nothing (F15).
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

### The maps are interpretable, and the series does not explain them

This is the result that makes the architecture more than a convenience. Taking one ligand crystal's residual after the shared fields and comparing it voxel by voxel with the natives at the same voxel, which is PanDDA's idea rather than a basis expansion, produces something that reads like an ordinary difference map. Three side chains carry the full double-conformation signature, negative density on a modelled atom and positive density where a named rotamer of the penultimate library would put one, at 0.5, 0.7 and 0.9 A. Nothing in the analysis was told where the binding site is, and the same region recurs in a second ligand crystal that the global power test had missed entirely.

The complement matters as much. Fitting that map on the six shared components explains 18.3 per cent of its power at a correlation of 0.36, and at the lobes themselves they take only a tenth to a third; in three of the five readings the exceedance grows once the background is removed, because the background had been absorbing a little of it. So the shared series carries collective deformation and the residual carries conformational change, and they do not overlap. It also answers the worry that an orthogonal decomposition is not a localised one: these maps are not built from the components at all, so nothing about them depends on how the shared subspace is split.

Two things stand between this and a figure. The rotamer coincidence has no null, and the obvious one is cheap, the identical test on a native crystal. And the exceedance is still computed against a global standard deviation while a tenth of this crystal's map exceeds four standard deviations, so a global offset is present alongside the local features; a local mean and spread would stop the one passing for the other. The locations and the geometric coincidences are what should be trusted now, not the magnitudes.

### What is open

The ligand work stands as a pilot that confirms the absence of sensitivity: one crystal of eight is detected, and it is the one with the highest occupancy. The local version of that test, scoring residual density at each ligand's known site rather than its total power, has not been run and is the version that could work. The flip criterion remains uncalibrated. The rotation of the significant map components toward spatial sparsity, which F6 calls for, has not been run, and until it is, nothing should be concluded from the components' lack of localisation. The native null for the rotamer coincidence and the windowed local mean and spread are both unrun and both gate F15.

The paper compiled: `latexmk -pdf -g main.tex`, 11 pages, no undefined citations or references. The only paper change on this branch is F18, two sentences of prior art in the related-work paragraph and one bibliography entry.

### Figure 1 rebuilt on p-values (30 December, 01:55)

The figure now runs setup, individually refined structures, difference maps, warp field, with both arms in
every data panel and one molecule scale across the row. Counts of called components are replaced by
Monte-Carlo p-values for the leading share, 5000 simulations each.

The result is sharper than the one it replaces. Restrained refinement reaches the floor of the test in both
arms, and its two leading directions agree with each other at cosine 0.999 while standing at cosine 0.01 or
below from the motion that was planted. The earlier reading, that the spread follows the soft modes of the
restraint network, understated this: the refinement does not merely scatter along soft directions, it returns
one confident direction that is the same in both arms and is not the motion.

Two corrections came out of the session. The isotropic null is wrong for an unwhitened warp fit, since the
coefficient covariance is the inverse of the fit's normal matrix; whitening by that matrix makes the null
exact and removes the spurious call. And a Fourier phase-sign error in the scratch toy module inverted every
map it drew through the origin, which cost an hour and a wrong intermediate claim. The repository's own
synthesis is correct, so no published figure is affected.

The displacement can also be read straight off the difference map, by its gradient against the curvature of
the reference density. That estimator recovers the planted motion at cosine 0.973 and agrees with the warp
field at 0.960, which gives the figure an internal check that costs nothing.
