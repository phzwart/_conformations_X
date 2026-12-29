# Free log-likelihood of the first-order fit, and a shared structure refined on all crystals

28 and 29 December 2026. Mac1, DMSO crystals of Zenodo 6974665, data of the fit to 2.5 Å. The atomic model stays fixed during the field fits: scale, solvent and error terms plus a first-order perturbation (rigid motion, stretch, three warp fields, three B fields, density) are fitted. This is not a refinement (author, 28 December).

## Deposited models

All 34 crystals have their own restrained model in the deposit (Dimple, Refmac, 1.05 Å), all started from one P0110 model. R work 0.168 on average (0.163 to 0.177), R free 0.186 (0.180 to 0.194). The 5% free set is practically the same in all 34 (7 of 6976 reflections differ in any crystal). Table: `results/mac1_dmso_deposited_R.csv`.

The models differ by 0.023 Å per atom after superposition (one atom of residue B120 left out). Stretch 0.012, smooth warp 0.013, local rest 0.014 Å.

## Warp from the coordinates against the warp from the intensities

The deviations of the 34 models are projected on the same smooth basis; their three leading patterns are compared with the three warp numbers per crystal of the fit to intensities, free reflections left out.

| | 34 crystals | without P0102, P0113 (fit on 34) | fit on 32, refined shared structure |
|---|---|---|---|
| warp 1 | 0.87 | 0.96 | 0.98 |
| warp 2 | 0.84 | 0.56 | 0.96 |
| warp 3 | 0.90 | 0.91 | 0.92 |

Signs of the patterns are arbitrary and left out. Atom by atom the smooth parts correlate at 0.53, positive in all 34 crystals; crystals shuffled 2000 times stay below 0.26. Stretch agrees at 0.95 once the change of each cell is added, since the fit works in a common cell. Both routes use the same crystals, and the 1.05 Å data contain the 2.5 Å data: agreement of two methods, not a replication. The other review (2026-12-28-1408-warp-smoke, F20) finds that warp 1 follows the measured cell.

## Free log-likelihood

Fields and all numbers per crystal come from working reflections (10 320 of 10 830; 510 free, the same in all crystals). Two scores:

- **Series:** a free intensity of crystal n is predicted from the other crystals' measurements of the same reflection, moved to the state of crystal n. Those measurements are free reflections too; they inform the common value and, for the density layer, the density components at that reflection.
- **Model:** predicted from the shared atomic model alone, the usual free score.

Drop in minus log-likelihood per crystal, series score. Intervals: 95%, bootstrap over the 510 reflections.

| Layer | 34 crystals, starting structure | 32 crystals, starting structure | 32 crystals, refined structure | Crystals (last column) |
|---|---|---|---|---|
| rigid | 27.7 | 26.6 | 30.8 [23.1, 38.4] | 32 of 32 |
| stretch | 12.6 | 12.6 | 12.7 [5.9, 18.8] | 32 of 32 |
| warp | 3.9 | 2.4 | 4.3 [-2.5, 10.3] | 24 of 32 |
| B fields | 5.9 | 5.8 | 6.8 [2.5, 11.3] | 28 of 32 |
| density | 135.7 | 120.0 | 108.4 [95.4, 123.6] | 32 of 32 |
| all | 185.7 | 167.4 | 163.0 [149.6, 177.0] | 32 of 32 |

- **The warp alone is not clear of zero.** Random warps gain 0.1 to 0.3 per crystal (32 crystals).
- **Random B fields and random density** (34 crystals) stay below the real ones; random density lowers the score.
- **Model score:** movement and B together gain 0.7 per crystal, 17 of 32 improve. The model error covers the signal.

## Shared structure

One structure against the pooled intensities of 32 crystals (without P0102 and P0113, on the author's instruction), 143 127 reflections to 1.05 Å, intensity likelihood of phridge, restraints of cctbx with the geostd library. Three rounds of coordinates, then isotropic B; solvent and scale refreshed in each. Error model estimated on working reflections.

| | Start | Refined |
|---|---|---|
| R work / R free, 1.05 Å | 0.186 / 0.200 | 0.177 / 0.193 |
| R work / R free, to 2.5 Å | 0.181 / 0.208 | 0.177 / 0.202 |
| Free log-likelihood per reflection | -0.203 | -0.174 |
| Bonds, angles | 0.004 Å, 0.75° | 0.011 Å, 1.11° |

- Protein atoms move 0.08 Å rms. Free scores stop improving after the second round.
- Movement and B gain 54.7 per crystal around this structure against 47.4 around the starting one. With density included the final score is 4.6 per crystal worse [2.8, 6.3].
- The warp numbers of the crystals are the same around either structure (principal cosines 0.998 or higher).
- Not done: the fields were not fed back into the coordinates. Hydrogens, alternate conformations and anisotropic B are missing.
