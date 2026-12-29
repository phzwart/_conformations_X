# Bulk solvent and ordered waters that move with the model, Mac1 at 2.5 Å

28 December 2026. Decided by the author: the bulk solvent "definitely has to shift with the model".

## Model

The solvent edge and the 582 ordered waters follow the nearest protein atoms. They use the same rigid motion, stretch and warp fields, with the same number per crystal, so the model gains no parameters. The edge is a first-order term on the smoothed mask.

The waters have to ride because the mask in the fit excludes them. A mask from protein alone correlates with the fitted one at 0.47, and one with waters at 0.99.

## Checks

The moving edge against a recomputed mask, correlation by resolution range:

| Motion | Beyond 8 Å | 8 to 4 Å | Below 4 Å |
|---|---|---|---|
| Shift | 0.93 | 0.92 | 0.89 |
| Rotation | 0.81 | 0.83 | 0.81 |
| Stretch | 0.89 | 0.84 | 0.79 |

For the warp fields the correlation is 0.40 to 0.79. The edge term is 0.31 to 0.41 of the atom term beyond 8 Å and 0.05 below 4 Å. The riding waters are 0.33 to 0.51 of the protein term at every resolution.

## Results

Mean gain per reflection on held-out crystals, 34 crystals, six splits, one Sobol draw.

| Layer | Fixed solvent | Moving solvent |
|---|---|---|
| Rigid motion | 0.0501 | 0.0565 |
| Stretch | 0.0229 | 0.0261 |
| Three warp fields | 0.0199 | 0.0234 |
| Three B fields, with the molecule term | 0.0172 | 0.0173 |
| Three density components, over the last fit without density | 0.2013 | 0.1918 |
| Total | 0.3175 | 0.3209 |

- **Movement.** Before density, moving solvent predicts better in 34 of 34 crystals (0.0138). With density in the model the difference is 0.0040 (24 of 34).
- **Density.** The gain falls by 5% and the variance of the components by 7% (1.75 to 1.63 in units of 1e-4). Density stays the largest layer.
- **B field.** Unchanged. B98, B99, B100, B104 and B132 to B134 pass the limit for searching all residues, as before. In molecule A neither the Lys102 nor the Ile131 loop stands out for the three fields together, and the Phe156 loop does so in neither molecule.
- **One pattern over the crystals.** It remains: cosines between warp, B and density numbers 0.90 to 1.00. Warp field 1 against the amount of solvent goes from 0.90 to 0.76.

## What the density components look like

Mean squared density per unit volume, relative to the whole cell. The rows below the line are made-up changes put through the same calculation.

| Map | Protein | Waters | Bulk solvent |
|---|---|---|---|
| Component 1 | 0.91 | 1.26 | 1.02 |
| Component 2 | 0.96 | 1.26 | 0.95 |
| Component 3 | 0.96 | 1.17 | 0.97 |
| Every protein atom shifted by itself | 1.69 | 0.60 | 0.51 |
| Every B changed by itself | 1.65 | 0.62 | 0.53 |
| Water occupancies changed | 0.53 | 5.64 | 0.58 |
| Noise | 0.99 | 1.01 | 1.01 |

The components are spread through the cell almost as noise is, with a small excess at the waters. Residues A105, B2, B99, B102, B104, B105 and B132 still pass the limit for searching all residues, so a small localised part sits on a flat background.

The components are nonetheless shared between crystals: they improve 34 of 34 held-out crystals, and random components improve 11. Simple patterns in the measurements explain at most 2.4% of any component: scale by resolution, direction, powers of the amplitude, index l, and centric class.

## Reading and limits

Most of the density layer is a reproducible pattern over the reflections, and its map does not look like a change in atoms. Its origin is open. Errors made when a component is estimated also spread evenly, and their share has not been separated. The components should not be called density changes until this is settled.

The edge is first order and less exact for the finer warps. Water B values and occupancies are fixed.

With data to 1.6 Å part of the pattern does fall on protein and waters: see `beyond.md`.
