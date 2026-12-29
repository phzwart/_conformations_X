# Waters and alternate conformations in the perturbation maps

28 December 2026. Asked by the author: "Can we identify water peaks in the perturbation maps?" and "What about altloc and unmodelled altlocs?" No twinning is assumed, as the author asked.

Maps: the three density components of all 34 crystals, 20 to 1.6 Å, movement and B removed. Limits come from the same maps with random signs on the reflections, so they are set against the map's own even background. They cover the search over all sites and components (5%).

A first pass set its limits by shuffling the crystals (`wat2.py`). It flagged 580 of 582 waters, because the even background repeats between crystals as well. It is not used.

## Waters

- **Modelled waters.** 45 of 582 pass the limit: 32 gain or lose density and 13 shift. Above 3 sd there are 56, 69 and 50 waters in the three components, where 1.2 to 1.4 are expected.
- **Free peaks.** 37 peaks pass 5.5 sd. 17 lie on modelled waters, which fill 4% of the cell.
- **Sites without a modelled water.** Six have a hydrogen-bond partner. Two of them are the same place beside Asn A150, which fits an alternate side chain better (below). The others are near A3 (two), A105 and A107.
- **Size.** The strongest waters change by 0.15 to 0.21 of a full water over the whole set of crystals.
- **Where.** The start of molecule A holds 9 of its 13 waters above the limit. The Lys102 loops hold 6 of 25 in B and 4 of 27 in A. In component 2 the waters around A3, A4, A55, A104 and A107 lose density together, while those at B104 and B105 gain. The Phe156 loop of B (0 of 13) and the Ile131 loop of A (0 of 14) are silent.

## Alternate conformations

None of the 34 models, nor the reference, holds an alternate conformation or a partial occupancy. All of them are therefore unmodelled.

10 262 side-chain alternates in 255 residues were tested, with the backbone fixed. Two signs were asked for: density in the average map at the alternate place, and an exchange between main and alternate place from crystal to crystal.

| Residue | Average map, z | Exchange, z | Change over all crystals |
|---|---|---|---|
| Asn A150 | 4.0 | 7.2 | 0.07 |
| Lys B90 | 3.7 | 5.7 | 0.06 |
| Gln A107 | 3.3 | 5.0 | 0.06 |
| Lys B163 | 4.0 | 4.6 | 0.03 |
| Arg A148 | 3.4 | 4.4 | 0.03 |
| Ser A166 | 3.2 | 4.2 | 0.04 |

- The six residues have both signs (average above 3, exchange above 4). None of 40 random maps gives one.
- Limits for searching everything are 3.8 (average) and 4.1 (exchange). Asn A150 and Lys B163 pass both. 8 residues pass the first and 19 the second.
- Leu A75 and Asn A159 have an alternate in the average (5.3, 5.0) with no exchange (at most 1.1 and 2.0).
- Lys102, Ile131 and Phe156 pass neither limit in either molecule. The nearest is Lys B102, exchange 3.7.
- Arg A148 has modelled waters at the alternate place (1.3 Å), so water and side chain are confounded there.

## How much of the pattern this is

Share predicted on held-out reflections, components 1 to 3:

| Terms | Share |
|---|---|
| Modelled waters: gain, shift, B | 0.031, 0.037, 0.007 |
| As many made-up waters at empty places | below 0 |
| Protein atoms: shift and B | 0.033, 0.055, 0.021 |
| Protein and waters | 0.067, 0.113, 0.017 |

The specific peaks are real, and about nine tenths of the pattern is still unexplained by atoms at the modelled places. The held-out share is a lower bound, since thousands of terms are estimated with error.

## Limits

Backbone alternates, which matter for the loops, were not tested. Occupancies from the average map are rough. Phases come from a model without alternates.
