## Summary

The 34 findings left open in the December consolidated review were walked against the paper as it now
stands. None bears on a claim the paper makes: eleven concern material cut since, four were answered
by the warp-plus-modifier rebuild, two are reported in the paper as negatives, six are corrections the
reviewer made to their own scripts, and the rest are observations. One defect is live and was carried
into the repository with the analysis code, and one reproducibility gap remains around the figure data.

## Action items

- [ ] `code/mac1/iw.py:4` **The resolution limit depends on import order.** One module sets it to 2.5 at
  import while the other defaults to 2.0 and names its output folder after it, so the wrong value is
  silent. Left unchanged tonight because these modules produce the paper's numbers.
- [ ] `general` **Neither Figure 1's nor Figure 2's data can be regenerated from the repository.** The
  arrays are exported artifacts and their generators sit outside, which is what made last night's
  Figure 1 diagnosis take four attempts.
- [x] `general` **Reconcile the December backlog.** Done: nothing in it moves a claim.

## Feedback

### Figure 3

Checked for the defect found in Figure 1. It draws scalars, so the analogue is a value on the wrong
label, and every annotation matches its source, with the three field levels in the order the basis
defines and agreement falling monotonically with length scale. The one reservation is the null
standard deviation, whose stored value is 8.39 where a reconstruction of its definition gives 8.26;
the definition is worth confirming before the number is defended. Figure 5 draws no vectors and its
counts were already reproduced from its own script.

### What the backlog turned out to be

Cut from the paper: the ligand-crystal detection work and its within-crystal control, the residual-map
analyses against the fitted common amplitude, the four-atom square toy that urea replaced, the reading
from localisation, and the scoring of all 62 crystals against the apo reference. Searching the
manuscript for each subject returns nothing.

Answered by the rebuild: the density layer is absent from the reported model, rank three replaced the
question about a fourth level, the null is whitened by the fit covariance as the figure caption states,
and the modifier field is both implemented and reported in the layer table.

Already in the paper as negatives, in the paragraph on checks that came back empty: the overlap with
published mobile regions, which does not survive the reference-B control, and the comparison with
refined anisotropic displacement parameters.

The one that could have been live was a silent column mismatch between the fitted fields and their
coefficients. The code in the repository pairs them through the same index the rows follow, in the fit
and in the Figure 2 generator alike, so the defect is not present here.

### Readiness

Nothing in the backlog blocks a line-by-line read. The two open items above are about the repository
rather than the argument, and neither changes a sentence.
