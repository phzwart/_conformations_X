# P0102 and P0113 against the series of the other 32

28 December 2026. Asked by the author: refit the 32, "take those basis functions and the starting model", keep them fixed, "refine the expansion coefficients, but then also look at the difference maps", and find what the two crystals have in common.

## Series of the 32

- The movement and B fields are the same as before (overlap 1.00, 1.00, 0.96 for both). The second warp field shrinks from 0.062 to 0.040, and the second B field from 0.065 to 0.045.
- Prediction of the 32 with movement and B is unchanged (0.0009, 16 of 32 better). With density it is slightly worse (-0.019, 8 of 32 better). Leaving the two out makes the series cleaner to read and does not make it predict better.

## The two with everything frozen but their numbers

| | P0102 | P0113 | 32, largest |
|---|---|---|---|
| Warp numbers 1 to 3, in spreads | -0.5, -4.8, 0.1 | 0.2, -4.2, -0.4 | 2.7 in field 2 |
| B numbers 1 to 3, in spreads | -0.4, -4.6, 1.6 | -1.0, -4.1, 0.8 | 2.3 in field 2 |
| Share explained to 2.5 Å, movement and B | 0.39 | 0.32 | median 0.22 |
| Share explained, with density | 0.76 | 0.68 | median 0.46 |

They lie far out along the second field, which the 32 already contain.

## What remains

Difference maps to 1.6 Å after movement and B are 1.58 and 1.28 times the median of the 32 (largest of the 32: 1.16) and agree with each other (r 0.51). With the density components the agreement falls to 0.18.

Four peaks of the average map pass 5.3 sd, all positive, in fractions of a full water:

| Site | P0102 | P0113 | Range of the 32 |
|---|---|---|---|
| Near O of Ser A80 | 0.19 | 0.15 | -0.03 to 0.05 |
| 3.8 Å from CG of Gln A107, 4.1 Å from O of A3 | 0.16 | 0.15 | -0.03 to 0.06 |
| Beside OE1 of Gln A107 | 0.14 | 0.15 | -0.06 to 0.05 |
| Near A106, at HOH 509 | 0.16 | 0.11 | -0.07 to 0.04 |

The last three lie in a lattice contact: residues 3 to 5 of molecule A against residues 105 to 107 of the next copy along c. Within 7 Å of the A107 peak there are 17 further positive features above 3.5 sd and 3 negative ones, on side-chain atoms (OD1 and CB of A105, OE1 of A107) and waters (318, 376, 397, 509). This fits a contact that is more ordered, or an extra species at low occupancy. The data do not decide.

A flipped side chain does not explain the contact (best exchange for A3 to A5 and A105 to A107: 3.2, limit 4.1). Four side chains elsewhere do exchange: Asn A150 (6.1), Lys A163 (4.5), Asn B20 (4.4), His A119 (4.2).

Signs of the components in the earlier files are arbitrary. In these two crystals the waters at A3 to A5 and A104 to A107 gain density.

## What the two have in common

- Ordinary: a, c, volume, Wilson B, solvent terms (all within 1.7 spreads, ranks 8 to 30 of 34).
- Processing: same day, same programs, same wavelength for all 34. The files hold no plate, drop, soak or collection date.
- Unusual: strong data (median I/sigma rank 1 and 3 of 34), the poorest fit to the common model in molecule A (0.055 Å, ranks 1 and 2), and a high R work in the deposited refinement (ranks 2 and 4 of 34).

## Limits

- The two were picked out by their maps to 1.6 Å, so their distance from the 32 is partly selected.
- The 32 helped to build the common structure and the fields. Counts of unusual residues are therefore not quoted. The peak heights are large against the whole range of the 32.

## DMSO, or a ligand that went unnoticed?

Asked by the author at 19:31.

- **Labels.** The deposit names no crystal as DMSO-only. The 34 were taken as such because they fall in a shared number range and carry no PanDDA event files. The deposit gives event files only where a ligand was detected. A crystal soaked with a compound that nobody saw would look the same. Only P0075 is described as a DMSO soak in a later paper of the same laboratory. Table S2 of Gahbauer et al. lists the datasets and was not accessible.
- **Search.** Water, DMSO, a six-membered ring and a purine-sized molecule were moved through the average difference map of the two, in all orientations, with a clash limit to protein. Limits come from eight maps with random signs.

| Probe | Best place | Occupancy there | Limit | Ratio |
|---|---|---|---|---|
| Water | contact, 0.1 Å from the A107 peak | 0.17 | 0.104 | 1.6 |
| DMSO | same place | 0.05 | 0.036 | 1.5 |
| Six-membered ring | same place | 0.06 | 0.042 | 1.4 |
| Purine-sized | same place, 1.8 Å | 0.04 | 0.031 | 1.2 |

- The contact is the best place for all four probes, in both crystals at nearly equal occupancy. A single atom does as well as any molecule, so the shape does not identify a ligand. DMSO at about 5% occupancy is possible.
- The ADP-ribose site is empty for all probes in both molecules (at the level of random maps). A ring or purine-sized ligand there would have to stay below about 4%.

### Update, 19:51

A later paper from the same laboratory (Correy et al., bioRxiv 10.1101/2024.08.25.609621) states that its PanDDA background map came from "34 DMSO-soaked crystals as described previously", with P0075 as the DMSO reference structure. The deposit holds exactly 34 crystals in the shared range without event files, P0075 among them, and P0102 and P0113 too. The two are therefore very likely DMSO controls. The match rests on the count and on P0075; the table with the names was not accessible. A compound soak is now an unlikely explanation. DMSO itself, or a more ordered contact, remains.

### Swapped crystals?

Raised by the author at 19:54: extra density that the others lack could mean that crystals were swapped. A label cannot exclude that, so the 153 ligand-bound models of the deposit (216 ligand poses) were compared with the maps.

- One ligand lies near the contact: S7F of 5SPU, 3.6 Å from the A107 peak. The next is 7.9 Å away.
- Placed in its deposited pose, S7F refines to 1.2% in P0102 and 0.6% in P0113 (largest of the 32: 1.7%). Its sulfur atom has no density. After small moves of the pose the average is 1.3%. The compound is therefore not present at a level that explains the peaks (11 to 19% of a water).
- Every other pose of the deposit stays at about 2% or below with the two crystals taken together.

A swap with one of the modelled ligand crystals is thus excluded at this level. A swap with a crystal whose compound was never seen to bind cannot be excluded.

### The authors' table, 19:59

The author supplied the supplementary tables of Gahbauer et al. (sheet "X-ray_all_datasets").

- All 34 crystals are listed as `dmso_only`, P0102 and P0113 included, and no other crystal is. F16 is settled.
- Same day (17 July 2020), beamline (ALS 8.3.1), strategy and dispensed volume (40 nl) for all 34. Soaks lasted 2:03 to 2:54 h; P0102 2:44, P0113 2:54, the longest. Soak time does not follow any of the three warp fields among the 32.
- P0102 and P0113 share the lowest mosaicity (0.08 degrees, with P0075 and P0098) and have the third highest and highest outer-shell CC1/2.
- Among the 32, lower mosaicity goes with field 2 in the direction of the two crystals (rank r 0.51, p 0.003) and with more density at the A80 site (r -0.55, p 0.001). These are the strongest of 28 correlations tried, so the first is suggestive and the second borderline to good after correction. The two crystals look like the end of a trend in crystal order.
- One compound crystal of this paper was collected on the same day (P0577, 5SOI). Its ligand sits in the adenosine site, which is empty in P0102 and P0113. Crystals of other projects from that day are not in the table.

A swap is therefore not needed to explain the density. It cannot be excluded by a table.
