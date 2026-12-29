# Crystals where PanDDA found nothing

28 December 2026. Asked by the author: "we need to show that either nothing is there and the [fitted] coefs fall inside the manifold from earlier or if something else happens".

## Method

20 crystals drawn at random (seed 20261228) from the 254 soaked crystals of Zenodo 6974665 that PanDDA did not flag, out of those in space group P43 at better than 1.6 Å. Drawn before any map was made. Same treatment as the ligand crystals: the series of 32 DMSO crystals stays fixed, each new crystal gets its own scale, solvent, 24 rigid and stretch numbers and 7 warp and B numbers, then 3 density numbers.

Two references, both from crystals the series never fitted:
- **Inside the manifold.** Distance of the nine numbers (3 warp, 3 B, 3 density) as an F ratio against the spread of the training crystals. Each of the 34 DMSO crystals is placed in the series of its own fold, which never saw it: median 0.89, largest 5.53.
- **Above the base level.** Strongest local feature of the Stein map, smoothed over 1 Å, in multiples of the spread of the 34 DMSO crystals at that position. Each DMSO crystal against the other 33: median 4.6, largest 6.5.

## Result

Three outcomes, and all three occur.

**Inside, and nothing there: 7 of 20.** P0626, P1889, P1898, P1915, P2010, P2064, P2121 sit at F 1.5 to 18.7 with no feature above 6.5. Four of them (P1889, P1898, P1915, P2121) are indistinguishable from a DMSO crystal on both counts, F 1.5 to 3.3 and unexplained density 0.96 to 1.75 of a DMSO map. For these the answer is the one the author wanted: nothing is there, and the numbers fall inside the manifold.

**Outside the manifold as whole crystals: 13 of 20.** F 3.4 to 1367, with no local feature. This is not a ligand effect: the distance follows cell axis c (rank r -0.92) and the unexplained density follows the distance (rank r 0.97). The 32 DMSO crystals span c 39.44 to 39.65 Å; nine of these crystals lie below 39.44, down to 38.62 Å, most of them collected at SSRL months after the DMSO set. Their poses are also worse: the reference model places into them at 2.0 to 8.3 spreads of the 32. The series extrapolates badly outside the cell range it was trained on, and says so loudly rather than quietly.

**Inside-ish but with something there: 2 of 20.**

| Crystal | Compound | F (all nine) | Strongest feature | Where | Occupancy | Its own base level |
|---|---|---|---|---|---|---|
| P1833 | R5324 | 188 | 9.6 | 0.2 Å from the pose R5324 takes in P1921 (5SPP) | 0.11 | +7.4 |
| P1968 | LL1_0018 | 88 | 7.6 | 0.5 Å from the pose LL1_0018 takes in P2069 (5SQN) | 0.07 | +7.9 |

Both features were found blind, with no ligand position used, and in both the blind maximum of the whole cell lands on the crystal's own compound. The deposited occupancies of those compounds elsewhere are 0.24 and 0.20 (1-BDC 0.12 and 0.10), so these are the same compounds at roughly half the occupancy at which PanDDA caught them in another crystal.

Control: all seven poses tested lie 1.0 to 2.7 Å from the adenosine site, so "other crystals at the same place" means the same pocket. At P1833's pose the other 18 crystals reach at most 7.6, at P1968's at most 9.6, and both of those values are the other of this pair. No third crystal comes near.

## What this says

- The manifold is a usable test, but it answers two questions at once. A crystal can leave it because something is bound or because its cell lies outside the training range, and here the second is the common case by six to one. The cell has to be read before the map.
- For crystals inside the cell range, the base level holds: 7 of 20 are quiet, and the two that are not carry their own compound.
- Two PanDDA misses out of 20 is consistent with what the authors expected of their own screen, and both are at occupancies near the bottom of what they modelled.

## Limits

20 of 254. The occupancies of the two finds use a pose from another crystal, not refined here. P1833 and P1968 are themselves outside the manifold (F 188 and 88) and have c axes of 39.18 and 39.26 Å, so part of their unexplained density is the extrapolation, not the compound. The 13 distorted crystals are not evidence of absence: a weak ligand in a crystal whose cell lies outside the training range would be hard to see, and the right fix is to widen the series over the cell.
