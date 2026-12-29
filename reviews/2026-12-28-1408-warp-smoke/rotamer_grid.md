# Alternate side chains from a blind angle grid: what the search itself manufactures

29 December 2026. Asked for by the author: "We need to show that from a single starting model we can rapidly generate altlocs by inspecting each crystal difference map, after scaling rotation strain and warp."

## The ground truth exists

The starting model carries no alternate conformations. The authors' own refined models carry them at 43, 79 and 112 residues for P1908, P1913 and P0577, with 38 residues alternate in all three. Recall and precision are therefore measurable, not merely assertable.

One limit on that standard: the 34 DMSO crystals have only dimple-refined models in the archive, and those carry no alternates at all. The hand-built alternates all come from ligand-bound crystals, so they say which states this protein occupies rather than which states an apo crystal occupies.

## The grid

For each of twelve candidate residues, chi angles were swept on a 20 degree grid and each trial entered as a signed pair, the new rotamer minus the modelled one, carrying one occupancy. The twelve are the union of two lists measured earlier: the side chains showing exchange across the 34 DMSO crystals, and the residues where the density components put their power.

## Every residue appeared to stand out, which is the fault

| Statistic | Value |
|---|---|
| observed range, best occupancy against the spread of the other crystals | 3.2 to 4.8 sd |
| permutation null, median | 2.8 sd |
| permutation null, 95th percentile | 4.8 sd |
| share of the null at or above the weakest observed value | 33% |

Taking the best of 34 angles crossed with 34 crystals produces 3 to 5 sd on permuted data. None of the twelve survives its own null.

Two further signs of the same fault. Seven of the twelve best fits carry a negative occupancy, which asks for less of the modelled rotamer rather than more of a new one, and is scale and B error being absorbed. Crystals 33 and 27 top 107 of the 306 trials against 9 expected each, so a per-crystal effect is entering a per-residue statistic.

## Status

Dropped. The per-residue search over a continuum of angles cannot be corrected into a detector: the null it has to clear rises with the size of the sweep.
