# Figure 1 session scripts

Exploratory scripts from the session that rebuilt Figure 1. They are kept for the record,
not as the reproduction path: the committed result is regenerated end to end by
`toy/urea_figure1.py`, which prints every number quoted in the caption and the paragraph.

Several of these are dead ends that the session discarded, and they should not be read as
results:

- `_sq*.py` — the four-atom square, replaced by urea because its exact systematic absences
  carried most of the apparent sensitivity (F5).
- `_as*.py`, `_stretch.py`, `_induce.py` — attempts to plant an antisymmetric stretch and to
  design restraints that favour it. Superseded by planting a single rocking motion.
- `_node.py` — a node statistic introduced on an intuition from high-resolution maps. It
  swings between 0.09 and 0.18 on the true map across ensembles and ranks the three
  representations inconsistently. Withdrawn.
- `_amp.py`, `_mc.py`, `_nscale.py`, `_hires*.py` — amplitude, crystal-count and resolution
  sweeps used to find a regime where the arms separate.

Every real-space map these scripts drew is inverted through the origin: they predate the
Fourier phase-sign fix in `ureares.synth` (F39, receipt R36). The numbers they print are
unaffected, since the tests run in reciprocal and displacement space.
