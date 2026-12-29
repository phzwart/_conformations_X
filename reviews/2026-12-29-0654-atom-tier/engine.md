# The per-atom tier runs on the FFT engine, not on the series' own derivatives

29 December 2026. Put by the author: "gradients in phridge are computed by fft and are correct."

## Why the series' own derivatives do not serve

The series computes its derivatives by direct summation over atoms in blocks, contracting each block straight into the 474-column field basis. That is affordable only because the per-atom Jacobian is never formed. Per-atom freedom needs the gradient itself: 3 x 2542 parameters per crystal, which as a dense Jacobian at 40739 reflections would be about 2.5 GB.

The FFT engine supplies it. Ten Eyck sampling with torch.fft, Agarwal first derivatives, and Gauss-Newton curvature by diagonal or by per-atom blocks, which is what preconditions an atomic refinement. Nothing in the existing fit changes.

## Agreement with the series

Reference pose, 4000 reflections to 2.5 Å, against the series' own structure-factor column.

| | Value |
|---|---|
| correlation | 0.999998 |
| slope | 1.000005 |
| intercept | -3.45e-05 |
| rms relative difference after scaling | 1.99e-03 |

## The accuracy left to settle

That 2e-3 is the sampling approximation, set by the grid resolution factor and the wing cutoff, against exact direct summation. The per-atom tier is expected to act at a similar level, so a model error of that size would swamp the quantity being measured. The grid has to be tightened, and the agreement rechecked, before the tier is fitted.
