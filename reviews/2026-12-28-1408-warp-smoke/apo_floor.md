# The floor: what a sparse per-crystal residual puts down when there is nothing to find

29 December 2026. Set by the author: "lets do single apo conformation only. rotate translate, stretch, warp. common density terms, and perhaps per crystal residual map for localized change, like we want to do for ligand stuff."

## The term

After the shared layers, each crystal keeps a residual. That residual is given a density map the crystal owns alone, found with an L1 penalty so it stays sparse and local, free to sit in several places, with no location assumed:

$$\min_{\rho} \; \lVert r - A\rho \rVert^2 + \lambda \lVert \rho \rVert_1$$

with $\rho$ real and space-group symmetric. The penalty is set per crystal as a fraction of that crystal's own $\lambda_{\max} = 2\max|A^{\mathsf{T}}r|$, the value above which the solution is identically zero, so the strength means the same thing for every crystal. Numbers come from half a crystal's reflections and the score from the other half.

## The operator was wrong twice before it was right

$A$ and its adjoint must form an adjoint pair or the gradient is wrong and the solver converges to something plausible and false. A dot-product test on random vectors caught two faults: a per-reflection weight divided in one direction and multiplied in the other, then a pair of library transforms whose normalisation conventions do not match. Built from explicit FFTs with the symmetry written out, the test gives a ratio constant to 4 parts in $10^{15}$.

## The floor

Best held-out gain over the 34 apo crystals, at the sparsest penalty tested:

| Statistic | Value |
|---|---|
| mean | -0.076% |
| standard deviation | 0.067% |
| worst | -0.230% |
| best | +0.037% |
| crystals above zero | 6 of 34 |

Sparsity holds mechanically: at the chosen penalty between 200 and 3000 of 1,889,568 grid points are nonzero, with peaks of 0.013 to 0.032.

No apo crystal retains localized density that survives a held-out test. The term declines to invent density where there is none, which is the specificity control the angle grid and the rotamer library both lacked.
