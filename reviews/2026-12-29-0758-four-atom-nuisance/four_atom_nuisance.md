# Four atoms with varying cells: the basis as an identifiability device

29 December 2026. Put by the author: "the 4 arom case proves that the PPCA shows real stuff, but this is made harder with scale and other stuff present. which is why we went warp". The outline marks this as a clean test still to run.

## What the test holds

120 crystals, 30 reflections shared by all of them, each crystal carrying a cell of its own, a molecular stretch coupled to that cell at the measured share of 0.45, a shear of its own that is independent of the cell, a scale, an overall B, a solvent term and noise. The planted shear is the real motion; everything else is nuisance. Recovery is measured two ways on the same data: an unrestricted principal-component analysis, and a projection onto the directions reachable by moving the atoms of the reference.

## The unrestricted analysis finds the nuisance

| | Motion | Cell | Scale | B |
|---|---|---|---|---|
| unrestricted PPCA | 0.266 | 0.302 | 0.292 | 0.930 |
| displacement basis | 0.994 | 0.071 | 0.109 | 0.164 |

Correlation of the recovered leading amplitude with each planted quantity. The unrestricted leading component is the overall B. The displacement basis recovers the motion and is close to blind to the rest, with its leading mode at cosine 1.000 to the planted shear and 96% of the variance in that one mode, against 67% spread over three.

So the basis separates motion from nuisance where an unrestricted analysis of the same data does not. It earns its place by identifiability rather than by describing the deformation well.

## Where it breaks

Motion shrinking against fixed nuisances:

| Shear | Cosine | r, basis | r, PPCA |
|---|---|---|---|
| 0.120 Å | 1.000 | 0.996 | 0.663 |
| 0.060 Å | 1.000 | 0.994 | 0.266 |
| 0.030 Å | 0.999 | 0.980 | 0.211 |
| 0.015 Å | 0.995 | 0.931 | 0.197 |
| 0.008 Å | 0.895 | 0.749 | 0.194 |
| 0.004 Å | 0.308 | 0.222 | 0.193 |

Nuisances growing at a fixed motion of 0.030 Å: the cosine holds above 0.99 to a cell spread of 0.060, five times what Mac1 shows, and falls to 0.022 at 0.120.

## What the basis cannot do

A motion planted orthogonal to every mode the basis holds, to 8e-16, is recovered at r 0.085 by the basis and 0.193 by the unrestricted analysis. Neither finds it, and nothing in the fit reports that it is there. A displacement the basis cannot represent is invisible, which is the counterpart of the identifiability it buys.

## Against the real series

Mac1's cell spread is about 0.012, comfortably inside the range where the separation holds. Its measured field displacement is 0.0086 Å rms, which falls where this test begins to degrade, at cosine 0.895 and r 0.749. The comparison is not direct, since the toy carries 30 reflections against 10830 and 120 crystals against 34, and more reflections move that edge down. It does place the real signal near the limit of what the separation achieves, which belongs in the paper as a measured boundary rather than an unconditional claim.
