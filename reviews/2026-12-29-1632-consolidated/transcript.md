### 11:20 author
After the Sobol-plus-ensemble comparison came back flat: "Ok, the density is a sink, so let's not use it and focus only on the warp fields. The density maps we get out should be associated with a basis for tweedy-stein style gradient maps for all crystals, instead of using it as a basis to improve the model. I think that is closer to what we need and a direct extension of the single crystal case."

### 11:25 agent
Refitted the series with the density components removed from the fit rather than from the scoring, since the fields themselves had been shaped in their presence. Stretch-to-warp-4 goes from +0.0156 to +0.0291 and from 29 of 34 to 34 of 34 crystals, with the random control at -0.0002. The four-level fields also become more torsional than the density-fitted four-level ones, so the fourth level was never the weak step. F1 and F2.

### 11:48 author
"I would like to estimate orthogonal components of the tweedy maps in an iterative fashion instead of doing a posthoc fit."

### 12:05 agent
Built it. The sigma_A feedback I added on top of the author's request ran away, driving sigma_A to the grid cap and the Stein response to zero; that part was mine and was removed. The variance-weighted decomposition that remained gave the same answer as the post-hoc SVD, which falsified my own diagnosis that heteroscedasticity was the problem: the per-reflection variance rises only 1.4-fold across resolution while the components rise fivefold.

### 13:31 author
On the empty flip scan: "Now, what I think you should do is run this in discovery mode first and try to look for signatures of density where this could be the case."

### 13:40 agent
The discovery scan found nothing, but the sanity check built into it failed first: the mean residual map was spatially indistinguishable from noise under every map convention, while the atomic model mapped the same way gives 1.8 on protein. Traced to the map reference. F3.

### 13:45 author
Disagreed with the reading that the shared structure is not localised: "Because it was orthogonal by construction, not localized by construction."

### 13:46 agent
Correct, and it withdraws my conclusion rather than qualifying it. A decomposition promises orthogonality only; local features that covary are mixed into one spread-out component, and unmixing is a rotation within the subspace, which leaves the span and its significance intact. F6.

### 13:50 author
"That is, we can do that using the FFT gradient stuff. That is in fridge. Not the not the Yankee shit that you coded up yourself using direct summation."

### 14:05 agent
Right, and my hour-to-two-hour estimate had costed the direct path. The engine's own jvp reproduces the direct columns but retains the whole FFT graph, costing 15.2 GB and 15 seconds a column; central differences on f_calc give the same columns at 0.9 seconds and under a gigabyte. The 28 ligand crystals took 593 seconds. F12.

### 13:51 author
On the toy geometry, after the square's absences were reported: "Can we turn this into a molecule?" then "Like like what about urea?" and, on placement, "I want my urea to be placed in such a way that there is that we don't have any extra extra symmetry."

### 14:10 agent
Urea built and gated: planar, not a parallelogram, not centrosymmetric, oblique cell, orientation moved to 117.3 degrees after 31.7 came within 14.67 degrees of a cell direction. No absences. The symmetry test I had specified turned out to have no power at four atoms, which only the null revealed. F4, F5.

### 14:06 author
On the 2D case: "For 2D case, we're not going to do any stretch. We just planned minor rotations. And no cell stretch."

### 14:08 agent
Agreed, and it dissolves the problem rather than working around it: with nothing affine in the model, the breathing mode's -0.427 overlap with uniform stretch cannot be exploited. The full-nuisance version was kept alongside, since the varying cell was what made the "plain SVD chases nuisances" panel convincing. Two panels, two claims.

### 14:11 author
"I want to show what happens with the map components when there is a flip. Oh, sorry, when there is a double confirmation." Then: "where we phase with the cis, where we phase with the trans, and where we phase with a 50-50 copy. And have a uniform or beta distribution or whatever it is on the occupancies."

### 14:30 agent
Ran all three models against three occupancy distributions. My prediction that all three would give the same component was wrong: under a uniform distribution the cis and trans components are nearly orthogonal to each other. Mean-centring removes the offset but not what the offset did to the per-crystal nuisance refinement. The recommendation survives for a better reason than I gave: phase at the mean occupancy. F8. The constant-versus-varying contrast held exactly as predicted, and is a limit of the method rather than a negative detection. F9.

### 14:45 agent
Also on record: the methylurea case was built to calibrate the Mac1 flip criterion and cannot. It returned zero pairs, but so did the null and the no-flip control, so the test has no power at that scale. Reporting it as "the criterion fails on a known flip" would have been wrong. F13.

### 15:10 agent
Ligand crystals fitted on the frozen native fields with the natives' coefficient covariance as a prior. The first pass put the natives themselves at Mahalanobis 246 against a chi-square expectation of 28, because the prior came from coefficients fitted against the EM common while these were refitted against the atomic model; re-derived self-consistently and leave-one-out, the natives sit at 8.8. One ligand crystal of eight is detected. F10.

### 16:32 author
"What I want you to do is I want you to look at all the branches that we have created and come up with a new novel branch that is final and authoritative because we've learned a lot since that we made different branches."

### 16:35 agent
Opened this branch from origin/main at a846c4c and surveyed the findings of all eight earlier review branches. Fourteen findings recorded, four of them marked as superseding or correcting named earlier findings, eighteen receipts. No paper source changed: the standing instruction is that paper sources stay unchanged for now, and each paper edit would need its own commit and the author's agreement per finding.
