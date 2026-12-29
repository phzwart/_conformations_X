### 14:07 author
"No, focus only on the new approach. And then we'll take care of the rest later."
### 14:07 author
"So for a smoke run, can you do this on 34 crystals using data to 2.5 angstrom only?"
### 14:08 author
On the levels of the Sobol hierarchy: "pick whatever you think is reasonable. Minimum one, maximum three."
### agent
Chose three levels, 20, 14 and 10 A. Ran two draws and six splits, then the same fit from a common cell after the recorded cells were seen to lower the prediction. The paper was not edited.
### 15:13 author
Asked how the warp modes are localised, whether that matches anything known, and what the density maps show.
### agent
Tested both against random fields and random-sign maps, and against the three flexible loops named in the literature (F5).
### 15:34 author
Wants at least 2 or 2.5 sampling points across each length scale, "because otherwise we're not well determined".
### 15:35 author
"I really want to turn this into something low rank like we discussed before."
### agent
Tested point density and the cutoff between levels, then fitted a strictly low-rank warp (F6, low_rank.md).
### before 16:10 author
"The trick that we're making for the coordinates, you should apply this to the b values as well." Wants a perturbation field for B, multiplicative and positive, and density last with "a very very high bar for being picked up".
### 16:10 author
"We're going to do this multi-scale like we did the coordinates."
### agent
Built and ran it (F7, b_field.md). Density components were added last, with all fields frozen.

### 16:42 author
"Let's do the bulk solvent first. That definitely has to shift um, with the model." Asked how this can be a low-rank perturbation, "especially if there is a rotation".
### 16:44 author
"Yeah, make it so."
### agent
Let the solvent edge and the ordered waters follow the nearest protein atoms with the same fields and numbers. Reran the six splits, then tested where the density components have their power (F8, solvent.md).

### 17:16 author
"How complete is our model? Also, let's use the field we generated and see if we can explain data beyond 2.5 that we didn't use"
### agent
Predicted 29 909 unseen reflections to 1.6 A in left-out crystals with frozen fields, measured the share explained, and tested twinning as a source of the shared pattern (F9, F10, beyond.md).

### 17:55 author
"What is the twin law?"
### agent
k,h,-l. Comparing the two estimates gives a mean fraction of 1 to 3%, where 3% had been stated; corrected in beyond.md and review.md (F10).

### 17:57 author
"Assume no twinning for now. Can we identify water peaks in the perturbation maps?"
### 18:12 author
"What about altloc and unmodelled altlocs?"
### agent
Tested all modelled waters, searched for new sites, and scanned side-chain alternates in the average map and the components (F11, F12, waters_altlocs.md).

### 18:28 author
Wants gradient, Tweedie and Stein maps per crystal from the model we have, "and then look at those and see if there's anything common".
### 18:31 author
Wants multidimensional scaling, UMAP or clustering of the 34 crystals to find "a natural partition", because "the harmonic expansion around a single mode might not be the best".
### agent
Computed the maps, tested leakage of the common model error, and tested groups and curvature (F13, F14, crystal_maps.md).

### 18:40 author
Refit the 32, keep the basis fixed for the other two, "refine the expansion coefficients, but then also look at the difference maps", because "I'm really wondering what is different in those crystals".
### 18:41 author
Asks for the common denominator of the two and whether the unit cell parameters explain them.
### on the call, before 18:44, author
The storyline for the paper: four atoms first; restraints appear as motion and a joint analysis with the SVD makes motion identifiable; this holds because everything else is constant; real crystals add packing and other effects, and the maps soak them up; hence the deformation fields; Mac1 at 2.5 A as the demonstration, predicting left-out crystals and unseen data beyond that resolution.
### 18:44 author
"So I would like you to work this theory and these descriptions into the outline of the paper. And tie the story up."
### agent
Refitted the 32 and tested the two (F15, second_state.md). Rewrote the outline (round 15) outside the repository.

### 19:31 author
Asks whether the extra density could be DMSO, "or other ligands", and the crystals mislabelled.
### agent
Read the deposit's README and file list, and searched the maps with four probes (F16, second_state.md).

### 19:51 author
Asks where to get the table, then "Can you go there?"
### agent
The supplements could not be opened. A later paper gives 34 DMSO-soaked crystals for the background map (F16, second_state.md).

### 19:54 author
"If there is added density there that ain't in the others they could have swapped stuff"
### agent
Compared all ligand poses of the deposit with the maps of the two crystals (F16, second_state.md).

### 19:59 author
Supplied the two supplementary tables of Gahbauer et al.
### agent
All 34 crystals are DMSO-only by the authors' table. Compared soak time and data quality with the series (F16, second_state.md).

### 20:05 author
Download a handful of structures with low ligand occupancy and explain them using the basis functions we have, one crystal at a time.
### 20:23 author
If we use Stein maps we get decent electron density levels. The residual maps that we can't explain are the base levels that we have to beat.
### agent
Eight crystals, ligand strongest in all eight against the DMSO base level (F17, low_occupancy.md).

### 21:25 author
Show that either nothing is there and the fitted coefficients fall inside the manifold, or that something else happens.
### agent
20 crystals drawn at random. All three outcomes occur; the cell range of the training set decides most of them (F18, pandda_negative.md).

### 22:13 author
See what a native and ligand series mixed together yield for the protein part; the warp is the interesting one.
### 22:15 author
Treat it as an iterative scheme: all crystals share the warp and stretch, sub-cluster on the density.
### agent
62 crystals, one shared displacement model, density clustered. The warp keeps the native directions but tracks cell; no ligand signature survives cell, and no density cluster beats a random split of the same sizes (F19, mixed_series.md).

### 23:02 author
The cell parameters are determined by the geometry of the molecule, not the other way around. It should be a directional stretching that we fit.
### agent
Confirmed on the authors' own models: one molecule takes up 0.23 of the lattice strain along c (r 0.83). Our warp 1 is predicted by the measured cell at R2 0.91, warp 2 and 3 not at all. Proposed a driven directional stretch (F20, strain_driven.md). Flagged a sign fault in the strain-tensor readout.

### 23:35 author
"We need to show that from a single starting model we can rapidly generate altlocs by inspecting each crystal difference map, after scaling rotation strain and warp."

### 23:50 agent
Pulled the authors' refined models: alternates at 43, 79 and 112 residues against none in the starting model, so recall is measurable. The 34 DMSO crystals have only dimple models, which carry no alternates, so the standard comes from ligand crystals alone. Built a chi-angle sweep with each trial a signed pair, new rotamer minus modelled.

### 00:15 agent
The sweep fails its own null: observed 3.2 to 4.8 sd against a null whose 95th percentile is 4.8 sd. Seven of twelve best fits have a negative occupancy. F21.

### 00:13 author
"fuck the search, lets take the built rotamers, consolidate and use it" — then, on the download of all 153 refined models: "no - only the dmso models".

### 00:15 agent
Reported that the DMSO models carry no alternates at all, so there is nothing to consolidate from them.

### 00:32 author
"Can we use known rotamer library and do real space refinement?"

### 00:40 agent
Installed cctbx-base for the penultimate library: 19 types, 237 named rotamers with modal angles and frequencies; moving atoms derived from bonding; terminal chi symmetry handled. Search falls to 1411 states over 280 side chains.

### 01:05 agent
Library route dropped. Five of 280 residues clear the null against 2.8 expected, winners are rare rotamers shifted 2 to 6 A, and none of the ten checked matches the authors' built geometry, the closest 72 degrees apart. Refining shared states into the ensemble mean was the design error. F22.

### 00:32 author
"fuck - lets do single apo conformation only. rotate translate, stretch, warp. common density terms, and perhaps per crystal residual map for localized change, like we want to do for ligand stuff."

### 00:45 agent
Built the sparse per-crystal residual. The adjoint test caught two faults in the operator before anything was fitted; rebuilt from explicit FFTs with the symmetry written out, ratio constant to 4 parts in 1e15.

### 01:45 agent
Apo floor: best held-out gain mean -0.076%, sd 0.067%, above zero in 6 of 34. The term puts down nothing where there is nothing. F23.

### 02:00 agent
Sensitivity fails. All eight ligand crystals inside the apo spread, P0577 at occupancy 0.26 giving +0.6 sd, while the Stein maps found the same eight at 7.1 to 24.2 times base level. A global held-out sum of squares cannot see a feature two orders of magnitude below it. F24.

### 00:35 author
"the warp field rotates a region slightly or so?" and then "What was the finest level warp?" and "Can we go down one level more?"

### 01:26 author
"Make it so."

### 05:00 agent
Four levels fitted at 20, 14.14, 10 and 7.07 A. The displacement layers improve, +0.0071 and better in 29 of 34, against a random control at +0.0008 and 17 of 34; the complete model is worse by 0.0017 and better in 15 of 34. Three levels stand, for a measured reason. F25.

### 06:30 author
"Make sure code models and results are in repo."
