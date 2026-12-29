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

## Correction, same day

The comparison above sets the rms of one distribution against the median of another and does not hold. The field sizes the fit reports, 0.075, 0.063 and 0.040 Å, are also not the displacement those fields place on an atom, which is twelve times smaller. Measured as the same quantity on both sides, the magnitude of an atom's displacement:

| Statistic | Independent refinement | Shared fields | Ratio |
|---|---|---|---|
| median | 0.0974 Å | 0.0058 Å | 16.8 |
| 75th | 0.1851 Å | 0.0088 Å | 20.9 |
| 95th | 0.4159 Å | 0.0159 Å | 26.2 |
| rms | 0.2744 Å | 0.0086 Å | 32.1 |

The ratio is about 32, not 2.5, and the deficit stands at every quantile rather than in the tail alone, growing from 17 at the median to 32 in the rms. The typical atom is not described adequately by the fields: it is described sixteen times too small.

The shared model moves atoms by hundredths of an ångström where independent refinement moves them by tenths, and it still improves held-out likelihood, so small coherent displacements carry signal. Whether the remainder is structure or the authors' own coordinate error is now the question the tier depends on, and it is settled by whether the large displacements recur at the same atoms and directions across crystals.
