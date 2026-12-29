# What the atom tier runs on, and what it must avoid

29 December 2026. Put by the author: "gradients in phridge are computed by fft and are correct", and "we can compute second deivatives for the positions and b values and use them as scaling options".

## Most of the machinery exists

`JointSiteRefinement` already runs damped Newton-CG on cartesian sites for the x-ray target plus a weighted geometry energy, taking the Hessian-vector product from the FFT engine and the restraint curvature from the geometry module, preconditioned by the geometry Gauss-Newton factorisation with the x-ray per-atom blocks supplied as an extra diagonal.

## Per-atom blocks alone are the wrong preconditioner

Measured in the engine's own documentation on a restrained 300-atom chain, conjugate-gradient iterations to 1e-6:

| Preconditioner | Iterations |
|---|---|
| none | 380 |
| diagonal (Jacobi) | 450 |
| per-atom 3x3 blocks | about the same as diagonal |
| residue block-diagonal | 170 |
| residue block-tridiagonal | 12 |
| full sparse factorisation | 1 |

The stiffness of a restrained chain sits in the relative displacement of bonded atoms, so it is off-diagonal by construction, and the per-atom diagonal of a randomly oriented bond network is nearly isotropic. The per-atom blocks earn their place only as the extra diagonal alongside a factorisation that keeps the coupling.

## The accuracy floor

The engine's agreement with exact direct summation improves to 5.6e-4 as the grid resolution factor goes from 1/3 to 1/4, then holds at 5.27e-4 through 1/5, 1/6 and 1/8. The floor is a model-definition difference rather than grid error, so a finer grid costs time and buys nothing: 0.6 s against 4.0 s for the same number. The same floor shows in the engine's own per-atom block test, where the block and the Hessian-vector product differ by 1.85% against a 1% tolerance. That is tolerable in a preconditioner and would not be tolerable in the effective-degree-of-freedom accounting, which has to come from the Hessian-vector product.

The sign error the documentation records in the per-atom blocks, where the Tronrud sum and difference weights were swapped, is fixed in this clone: the signature of that bug is 30 to 50%.

## The route in this environment

The client layer segfaults on import. cctbx and torch coexist in either order, so the cause lies in the client itself rather than in the pairing. The engine and the geometry curvature module import together cleanly, and between them carry the Hessian-vector products, the exact per-atom blocks, the restraint curvature and both factorised preconditioners. The tier therefore runs in-process against those, with the Newton-CG loop reproduced rather than imported, and needs no bridge, no worker and no client.

Two further points settled from the same source: the exact curvature operator is indefinite wherever the tangential curvature is negative, so the positive semi-definite surrogate is the right choice for Newton-CG; and the per-reflection curvatures come from the intensity likelihood already in use.
