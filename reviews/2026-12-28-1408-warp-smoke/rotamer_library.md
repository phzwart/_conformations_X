# A rotamer library with real-space refinement, and why the ensemble mean was the wrong target

29 December 2026. Asked for by the author after the angle grid failed: "Can we use known rotamer library and do real space refinement?"

## The library

The penultimate rotamer library as distributed with PHENIX: 19 residue types, 237 named rotamers, each with its modal chi angles and its population frequency. The atoms a given chi turns are derived from the residue's own bonding rather than a table, by cutting the axis bond and taking the distal component, which is correct for every type. The terminal chi of PHE, TYR, ASP and GLU is defined modulo 180 degrees; handling that symmetry is what keeps the already-modelled conformer out of the candidate list.

The search is then small: 1411 candidate states over 280 rotatable side chains, a mean of 5 per residue, each a refined geometry rather than a point on a sweep.

## The design, and its error

States were taken as shared across the apo ensemble and occupancies as per crystal, the same shape as the warp fields. Each candidate was therefore refined once, into the mean residual over the 34 apo crystals, with a restraint holding chi near its library value, and each crystal then given an occupancy on that fixed geometry.

Refining into the mean is the error. An alternate whose occupancy varies between crystals is what a mean suppresses, so the refinement settles into whatever survives averaging, which is noise together with the few features common to all 34.

## What came out

| Statistic | Value |
|---|---|
| residues clearing the 99th percentile of the permutation null | 5 of 280, against 2.8 expected |
| residues built by the authors, in the top 20 of the ranking | 11, against 7.4 expected |
| the same, in the top 80 | 29, against 29.7 expected |
| library frequency of the winning states | 0.1% to 5.3% |
| refined shift from the modelled position | 2 to 6 Å, against a map of sigma 0.0112 |

The geometry settles it. For the ten highest-ranked residues, the refined chi angles were compared with the nearest alternate the authors built: the closest agreement is 72 degrees and most are 99 to 130 degrees apart. Not one state matches.

Rare, extreme rotamers move the most atoms and so absorb the most noise, which is what the frequency column shows.

## Status

Dropped. The residue identities carry a weak signal in the top 40 of the ranking and none beyond it; the conformers are wrong throughout.
