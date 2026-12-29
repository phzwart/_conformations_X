# A native and ligand series mixed: shared warp, clustered density

28 December 2026. Asked by the author: see what a native and ligand series mixed together yield for the protein part, the warp above all, "as that can be influenced by the ligand presence"; and treat it as an iterative scheme in which all crystals share the warp and stretch while the density is sub-clustered.

## What was fitted

62 crystals: the 34 DMSO natives, the 8 with a modelled ligand, and the 20 soaked crystals PanDDA called empty. The reflection list and the Wilson scale stay those of the 34 natives, so every number is comparable with the native-only series. One displacement model (rigid, stretch, three warp fields, molecule B, three B fields) over all 62 at once. Density components come after it, with the displacement held fixed, and may be split per cluster.

The natives were all collected on one day at ALS, so native against ligand is confounded with collection batch. The 20 soaked crystals carry compound from the same later batches without a detected ligand, and are the control throughout.

## The shared displacement model

- The two leading warp fields and the two leading B fields of the mixed series are the native ones: principal cosines 0.968 and 0.963 for the warp, 0.980 and 0.963 for B. The third warp field is partly new (0.822) and the third B field is entirely new (0.099).
- The warp is four times larger than in the native-only series: field sizes 0.326, 0.103, 0.068 against 0.075, 0.063, 0.040. The extra motion is cell, not chemistry.
- It acts at the chain ends and the 100 to 106 loop (B1, A3, B71, B102, B67), 0.019 Å rms per unit number. At the adenosine site it is 0.017 against 0.019 elsewhere, so it is not concentrated at the pocket.

## Does ligand presence move the protein part?

The clean contrast, inside the later batches: 8 crystals with a modelled ligand against 20 soaked crystals PanDDA called empty. Hotelling T-squared, label permuted 5000 times.

| Block | As measured | p | With cell axis c removed | p |
|---|---|---|---|---|
| warp | 11.96 | 0.031 | 4.22 | 0.296 |
| B field | 9.48 | 0.053 | 1.75 | 0.664 |
| density | 8.96 | 0.061 | 1.26 | 0.761 |

The warp difference is there until cell axis c is taken out, and then it is gone. Cell c alone explains 27% of the warp numbers, 24% of the B numbers, 63% of the density numbers and 65% of rigid and stretch. The first warp number follows c at rank r -0.87, the first B number at 0.90.

One number of 24 survives on its own: the third of rigid and stretch, ligand against soaked 0.79 spreads, p 0.007. That is one test in 24 and is not claimed.

## Does the density sub-cluster?

Held out over crystals, which is the only honest way here (below). Components fitted on five sixths of the crystals; a held-out crystal is assigned from half its own reflections and scored on the other half.

| Grouping | Held out | Null of the same group sizes |
|---|---|---|
| one cluster | -51.21 | |
| ligand against the rest | -50.84 | random 8: -52.34 to -50.12 |
| native, ligand, soaked | -49.46 | random 34/8/20: -49.85 to -47.80, median -48.70 |
| short cell against long | -52.15 | worse than one cluster |

Any three-way split helps, because it buys components. The real grouping ranks 6th of 9 against random splits of the same sizes, so it is not special. The ligand split sits inside the random range, and two of six random splits beat it. Held-out crystals are put in their own group 25% of the time for the ligands, against 55% for calling everything the biggest group.

The density components themselves are not concentrated at the pocket either: power at the adenosine site 0.98 to 1.09 against 1.03 elsewhere outside the protein.

## Two faults found, which matter for the iterative scheme

- **Holding out reflections does not work here.** The common structure and the components are free per reflection, so a reflection the fit never saw has no prediction: its common structure comes back as zero and every model scores the same. A first version of this test did that and returned bit-identical scores for the ligand split, the three-group split and eight random splits. Model selection has to hold out crystals.
- **A per-cluster block collapses onto the shared block.** Nothing stops a cluster's components from reproducing the shared ones, or from trading off against the common structure when the loadings are not centred. Both happened. The fix is to centre every block over all 62 crystals and to orthogonalise each cluster's components against the shared ones at every step; a cluster's component is then a contrast between its members and the rest.

## What this says for widening the theory

- Sharing the warp over everything works and keeps the native directions, but at the moment the warp mostly measures cell. Before a ligand term can be read off the protein part, the series has to be told about the cell, either as a covariate or by widening the training set over the cell range.
- The density does not cluster by anything we know about these crystals. So a ligand term will not come out of sub-clustering the density as it stands; it needs to be a term of its own, which is the next piece.

## Limits

8 ligand crystals, and their occupancies are 0.05 to 0.14, so the thing we are asking the warp to respond to is small. The displacement model saw every crystal, so only the density phase is held out; a fully held-out geometry was not run. Random nulls are 6 to 8 draws, enough to place the real split but not to put a p-value on it.
