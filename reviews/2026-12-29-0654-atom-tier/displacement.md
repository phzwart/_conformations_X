# How far atoms move between crystals, and what the fields reach

29 December 2026. Opened by the author: "I still feel that we didnt solve the restraints-can-be-seen as motion issue we opened with - we only build deformation fields that do not yet yields models that are as good as individual refinements."

## The measurement

The trust radius has to come from outside our own fit. The authors refined every ligand crystal separately, so their models measure the displacement directly. Atomic rmsd from the reference, rigid pose removed first, over 36 refined models.

| | Value |
|---|---|
| rmsd, mean over models | 0.266 Å |
| rmsd, standard deviation | 0.066 Å |
| rmsd, range | 0.210 to 0.427 Å |
| the three shared warp fields, in quadrature | 0.106 Å |
| ratio | 2.5 |

Independent refinement moves atoms about two and a half times further than the shared fields do.

## The distribution matters more than the ratio

| Model | rmsd | median | 95th |
|---|---|---|---|
| UCSF-P1913 | 0.210 | 0.023 | 0.099 |
| UCSF-P1908 | 0.212 | 0.033 | 0.114 |
| UCSF-P0598 | 0.232 | 0.084 | 0.210 |
| UCSF-P1818 | 0.427 | 0.347 | 0.631 |

An rmsd at twice the 95th percentile, as in P1913, places most of the displacement in a few atoms. Medians of 0.023 to 0.09 Å across much of the set sit below what the fields already carry, so the typical atom is described adequately and the deficit belongs to a minority that move an order of magnitude further.

The deficit is therefore local relocation rather than a uniform stiffness. No smooth field reaches it at any length scale, which is consistent with the finest level earning nothing in the complete model.

## What this sets

A uniform trust radius at 0.266 Å would licence every atom to move when the measurement says almost none should, and the ensemble metric governs direction rather than which atoms. The tier wants to be sparse in atoms, which is where the per-crystal residual of the previous review pointed from the opposite direction.

Two limits on the figure: it carries the authors' own coordinate error, so the systematic part is smaller than 0.266 Å, and these are ligand-bound crystals, so part of the displacement is ligand-induced rather than intrinsic to the apo ensemble.
