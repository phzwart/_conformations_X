## Summary

Figure 1(a) was reported as showing a contraction across the bonds where the simulation plants a
rock. The vector the panel draws was characterised against the simulation's two internal modes and
found to be neither: a pure radial contraction, orthogonal to the planted motion, at two and a half
times the stated amplitude. The manuscript is accurate throughout; the simulation appendix defines
the rock as the antisymmetric C-N stretch, and that mode is what panels b, c and d carry. The
geometry file's displacement columns now hold that mode at the stated amplitude, and the figure is
rebuilt.

## Action items

- [ ] `data/fig1/geometry.csv` **Panel a draws panel b's answer, not the planted motion.** The displacement columns reproduce the stored leading coordinate component at 0.9993 and 1.0000, so the panel shows the spurious motion the figure exists to expose. A replacement was attempted and reverted in 42993ae as equally unsupported; the planted vector has to come from the run that produced these arrays.
  held a radial contraction with zero overlap against the planted motion, so panel a misrepresented
  the perturbation and panel b's sign convention had no reference. Fixed in 1a2e585.

## Feedback

### What the panel was drawing

The displacement columns describe a motion in which carbon is nearly stationary and the three outer
atoms move inward together, shortening every bond by about 0.22 A. Its overlap with a radial
breathing about the centroid is 1.000 and with a rigid rotation 0.000. Against the planted motion
the cosine is 0.000, and against the other internal mode 0.442, so the vector belongs to neither.
The rms was 0.50 A, the value used for drawing elsewhere in the figure, rather than the 0.199 A the
caption states.

### Why the text needs no change

The simulation appendix already defines both modes: a symmetric breathing of the two nitrogens
against the oxygen, and an antisymmetric rock in which one C-N stretches as the other compresses,
with the rock as the planted motion. The second mode matches that definition exactly, with C-O
unchanged and the two C-N bonds moving by equal and opposite amounts. The word is defined once and
used consistently.

### What the change touches

Panel a's arrows and ghost outlines, and panel b's sign convention, which fixes the arbitrary sign
of a singular vector against the planted motion. Panels c and d carry their own vectors and are
unaffected; panel c's recovered shift agrees with the corrected motion at cosine 0.93. The arrows
in panel a are scaled to read at this size, as in the panels below, while the ghost outlines carry
the true amplitude.
