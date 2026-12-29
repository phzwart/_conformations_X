# Projection onto acceptable geometry, nearest to the data step

29 December 2026. Put by the author in place of a penalised joint objective: "can we use an iterative projection approach, where we only refine (in a trust radius) against the data and subsequently project to the nearest configuration of the atoms where the geomtry is max reasonable away from the values and the final rmsd is what we expect?"

## What is solved

$$\min_x \; \lVert x - y \rVert^2 + \lambda E(x)$$

with $y$ the configuration the data step produced and $E$ the restraint energy of the previous section. $\lambda$ rises until the largest bond and angle deviations fall inside tolerance, so the tolerance is the quantity stated and $\lambda$ is an internal device that does not appear in the result. Steps come from the geometry module's sparse factorisation, with the identity of the distance term supplied as its extra diagonal. The geometry minimiser already in that module is not what is wanted here: it minimises the restraint energy alone, which would return the model to its starting point and undo the data step.

## It keeps about half of a random displacement

| Shake | Stages | Final max bond | Final max angle | Displacement kept |
|---|---|---|---|---|
| 0.05 Å | 3 | 0.0058 Å | 1.54° | 53% |
| 0.15 Å | 4 | 0.0152 Å | 1.96° | 47% |
| 0.30 Å | 10 | 0.0099 Å | 0.85° | 47% |

Half is the figure to expect: a random displacement lies about equally along the geometry-feasible manifold and across it, so about half survives. Keeping nearly all of it would mean the restraints never bit; keeping almost none would mean they governed the answer.

## The cost of a maximum

At the 0.30 Å shake the largest bond deviation holds between 0.035 and 0.043 Å through four successive increases of $\lambda$, while the rms falls from 0.0078 to 0.0010 Å. A few atoms hold the maximum up, and satisfying them costs four orders of magnitude in $\lambda$ for a configuration the rms reached much earlier.

A maximum is the more defensible criterion, since it is checkable bond by bond. It also makes the projection chase outliers, and in a refinement an outlying bond is often where the model is wrong rather than where the step was bad. Both statistics are therefore reported at every stage, so the criterion can be changed without rerunning.
