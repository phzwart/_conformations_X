# A local feature needs a local statistic: why the per-crystal residual sees no ligand

29 December 2026. The sensitivity half of the per-crystal residual term, run with the same operator, the same penalty scale and the same held-out split as the apo floor.

## The eight ligand crystals sit inside the apo spread

| Crystal | Deposited occupancy | Best held-out gain | Distance from the apo mean |
|---|---|---|---|
| P0577 | 0.26 | -0.04% | +0.6 sd |
| P1936 | 0.20 | -0.09% | -0.2 sd |
| P0604 | 0.16 | -0.01% | +1.0 sd |
| P1913 | 0.14 | -0.19% | -1.7 sd |
| P1864 | 0.12 | -0.09% | -0.2 sd |
| P2074 | 0.12 | -0.07% | +0.2 sd |
| P2385 | 0.10 | -0.08% | -0.1 sd |
| P1908 | 0.08 | -0.04% | +0.6 sd |

Apo floor for comparison: mean -0.076%, standard deviation 0.067%. The strongest ligand in the set is indistinguishable from a crystal with nothing in it.

## The signal is present and the statistic is blind to it

These same eight ligands were found earlier in the Stein maps at the authors' poses, at 7.1 to 24.2 times the apo base level, with fitted occupancies of 0.045 to 0.140. The data carry the ligand.

What fails is the quantity being compared. The held-out residual sum of squares is about 53, and a ligand at occupancy 0.1 contributes on the order of 0.05. Averaged over every reflection, a feature confined to a few cubic angstroms lies two orders of magnitude below the number it would have to move.

A second fault compounds it. $\lambda_{\max}$ is set by the largest $|A^{\mathsf{T}}r|$ anywhere in the cell, and that is a noise peak. Admitting the ligand requires the penalty to fall far enough to admit thousands of noise voxels first, because the ligand is nowhere near the most prominent feature of the residual.

## What this fixes

The sparse map may still be the right representation of local change. It cannot be judged by whether it improves the overall fit. Every detection that worked in this series is local, measuring density at a position against the spread of that same position across the apo ensemble; every detection that failed is global.
