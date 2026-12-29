# Low-occupancy ligands explained with the frozen series

28 December 2026. Asked by the author: download a handful of structures with low ligand occupancy and explain them using the basis functions we have, one crystal at a time. Then: use Stein maps, "the residual maps that we can't explain are the base levels that we have to beat".

## Method

Eight crystals of Zenodo 6974665, chosen before any map was made. Common structure, warp, B fields and density components come from the 32 DMSO crystals and stay fixed. Each new crystal gets its own scale, solvent terms, 24 rigid and stretch numbers and 7 warp and B numbers, from data to 2.5 Å. Maps run from 20 to 1.6 Å. The Stein difference is taken against what the series predicts for that crystal. The base level is the spread of the Stein maps of the 34 DMSO crystals at the same position, after the same treatment. The blind search smooths the map over 1 Å and looks for the strongest place outside the protein atoms; each DMSO crystal is compared with the other 33.

Check: P0102 and P0075, treated as new crystals, reproduce their stored numbers and maps (r 1.00).

## Result (movement and B taken out)

| Crystal | Deposited occupancy | 1-BDC | Density at ligand, e/Å3 | Largest DMSO crystal, same atoms | Occupancy from the density | Strongest feature, base levels | On the ligand | Strongest elsewhere |
|---|---|---|---|---|---|---|---|---|
| P1908 | 0.08 | 0.04 | 0.103 | 0.010 | 0.052 | 12.4 | yes | 7.7 |
| P2385 | 0.10 | 0.05 | 0.102 | 0.009 | 0.068 | 11.4 | yes | 6.2 |
| P1864 | 0.12 | 0.06 | 0.065 | 0.009 | 0.045 | 11.5 | yes | 5.5 |
| P2074 | 0.12 | 0.06 | 0.101 | 0.009 | 0.056 | 12.5 | yes | 9.2 |
| P1913 | 0.14 | 0.07 | 0.162 | 0.006 | 0.093 | 16.3 | yes | 5.4 |
| P0604 | 0.16 | 0.08 | 0.097 | 0.011 | 0.063 | 7.1 | yes | 5.9 |
| P1936 | 0.20 | 0.10 | 0.152 | 0.030 | 0.102 | 13.2 | yes | 7.5 |
| P0577 | 0.26 | 0.13 | 0.198 | 0.006 | 0.140 | 24.2 | yes | 6.6 |

- The strongest feature of a DMSO crystal reaches at most 6.5. All eight ligands pass it, P0604 narrowly.
- Deposited occupancies equal twice 1-BDC, a convention of the authors. The density gives 0.75 to 1.36 times 1-BDC. This estimate is the mean over the atoms; displaced water and the solvent edge are not modelled in it.
- With displaced waters free, the earlier map gives 0.034 to 0.154. The authors' pose beats 60 random turns in all eight (`results/low2.log`).

## What the basis adds

- Movement and B lower the unexplained density of the ligand crystals by 7 to 23%; the density at the ligand stays the same to within 5%. With scale alone, seven of eight ligands are the strongest feature. P0604 becomes the strongest only after movement and B.
- Density components lower it by 15 to 37% in all. Seven of eight ligands stay on top; P0604 falls to second. The components of the DMSO crystals were learned on 32 of them, so their base level is optimistic at that stage.
- Most of the gain here comes from the common structure and the base level of the DMSO series. The fields matter for the weakest case.

## P0102 and P0113 by the same standard

Their extra density survives in Stein maps: 0.09 to 0.20 of a water at the four places, against at most 0.07 in the 32. The strongest feature in either map is 5.1 base levels against the 32, within the range of ordinary DMSO crystals (up to 6.5). Neither holds anything like the eight ligands.

## Two errors found on the way

- The maps used before in this review (`d32.py`) are Newton steps with a weight. For the 16% of reflections with the smallest model amplitudes they are dominated by noise (rms 4 times that of Stein below e = 0.15). For the strong half they agree with Stein (r 0.91 to 1.00).
- In a first run the Stein coefficient, which holds the factor 2 for acentric reflections, was doubled again in the map. All densities above are corrected. The map file sent earlier (`mac1_stein_maps.mtz`) is written without that second factor.

## Limits

Eight crystals, chosen to have one modelled ligand site; the authors found all of them with PanDDA, so this says nothing yet about ligands they missed. Features elsewhere above 6.5 in P1908, P2074, P1936 and P0577 were not examined.
