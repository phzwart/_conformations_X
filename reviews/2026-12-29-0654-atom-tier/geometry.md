# Restraints to the model's own geometry

29 December 2026. The restraint set for the atom tier, built so that no monomer library is needed.

## Target values from the deposited model

Bond and angle targets are the distances and angles the starting model already has, so the restraint holds the model where it is rather than pulling it towards ideal values. Connectivity comes from interatomic distance within a residue plus the C to N peptide link. Dihedrals are left out, which leaves torsional freedom to the data while bonds and angles keep the local geometry sound.

2586 bonds and 3514 angles, at 0.02 Å and 3 degrees.

## The set behaves

| Displacement | Restraint energy |
|---|---|
| none, the starting geometry | 9e-29 |
| 0.02 Å rms | 6.5e3 |
| 0.05 Å rms | 4.0e4 |
| 0.10 Å rms | 1.6e5 |
| 0.25 Å rms | 9.9e5 |

Zero at the starting geometry is the test that the targets are the model's own.

## Conditioning

The curvature diagonal runs from 7.8e-04 to 2824 with a median of 718, a condition estimate of 3.6e6. Some coordinate carries almost no restraint, most plausibly a terminal atom that takes a bond and no angle. The measurement supports what the engine's own notes report: the geometry term needs a factorised preconditioner that keeps the bonded coupling, and the damping has to be chosen rather than assumed.
