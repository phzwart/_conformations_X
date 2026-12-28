# The warp in the molecule's own frame, and one likelihood for the series

Note, 28 December 2026. Starting point: the appendices "Displacement fields and local frames" and "Worked example: cyclophilin A" on `review/2026-12-27-2235-warp-theory` (commit `fceecce`). Nothing in the paper or in the calculations is changed by this note. The equations marked ✓ are checked on synthetic data in `checks.py`.

## Decisions

1. Stretch and warp are written in internal coordinates of the molecule. Rotation and translation then carry the molecule into each crystal, so the fields keep their meaning when unit cells differ slightly.
2. All strain is molecular. The unit cell is an outcome of it, and the model has no lattice-strain term.
3. The stretch stays, as the linear part of the displacement field.
4. The warp is a vector field written as a series, so that its components can be inspected one by one.
5. The basis of that series is orthogonal and explicitly free of restraints. Normal modes of the protein are excluded. Moving averages over the known atoms are acceptable.
6. The warp is integrated out of the likelihood of every crystal.

The equations below are a proposal that follows from these decisions.

## What is done now

The calculation runs in stages.

1. Scale, $B$, rigid motion and a uniform strain are fitted per crystal by weighted least squares.
2. A smooth warp is fitted to what remains, under a Gaussian-process prior with an amplitude and a correlation length. Each crystal receives one best value.
3. That best value is subtracted as if known. The common structure and the shared density components are integrated out when the errors of the crystals are estimated.
4. Shared modes are the leading singular vectors of the best-value warps.
5. Density components describe the rest. Where a displacement and a density change look alike, displacement takes the credit.

Three points need attention.

- **The uncertainty of the warp is lost.** Its prior has already smoothed the best values from which the modes are taken, so the prior can shape a mode that is later read as motion.
- **The frame is that of the crystal.** Calculated structure factors use each crystal's own cell. The derivatives for motion, strain and warp are computed once, in the cell and orientation of 3K0N. The common structure and the density components are tabulated on one reciprocal lattice. This serves the six cyclophilin crystals, whose cells and orientations are close, and limits the method to such series.
- **Strain has no prior**, while the warp has one.

## 1. Internal coordinates

Let $x_i$ be the position of atom $i$ in the common structure, in a frame fixed to the molecule with its centroid at the origin. In crystal $n$ the atom has the internal position

$$
y_{ni} = x_i + u_n(x_i)
$$

Rotation $Q_n$ and translation $t_n$ carry it into the crystal, and the orthogonalisation matrix $O_n$ of that crystal gives its fractional coordinates:

$$
r_{ni} = O_n^{-1}\,( Q_n\, y_{ni} + t_n )
$$

For symmetry operator $g$, with rotation $R_g$ and translation $\tau_g$, define the scattering vector as the molecule sees it:

$$
s_{ng} = Q_n^{\top} O_n^{-\top} R_g^{\top} h
$$

The structure factor becomes ✓

$$
F_n(h) = \sum_g e^{2\pi i\, h\cdot\tau_g}\; e^{2\pi i\,(R_g^{\top}h)\cdot O_n^{-1} t_n}\; G_n(s_{ng})
$$

$$
G_n(s) = \sum_i f_i(s)\, e^{2\pi i\, s\cdot y_{ni}}
$$

The displacement field appears only in $G_n$, the transform of the molecule. Cell, orientation and position decide where and with which phase that transform is sampled. A small change of cell moves the sampling points and leaves $u_n$ alone. In the synthetic check, a rigid molecule in a changed cell (about 1% on $a$) returns zero stretch when its own cell is used, and an apparent stretch of 0.064 Å rms when one common cell is assumed ✓.

Derivatives follow the same route:

$$
\frac{\partial F_n(h)}{\partial u_i} = 2\pi i \sum_g e^{2\pi i\, h\cdot\tau_g}\; e^{2\pi i\,(R_g^{\top}h)\cdot O_n^{-1} t_n}\; f_i\; s_{ng}\; e^{2\pi i\, s_{ng}\cdot y_{ni}}
$$

They are evaluated per crystal. Density components belong in the same frame, as densities $t_k(x)$ within the molecular envelope that are transformed at the $s_{ng}$ of each crystal. The correction to the common structure needs the same treatment.

## 2. The field as a series

$$
u_n(x) = \sum_{j=1}^{6} e_{nj}\, \sigma_j(x) + \sum_{q=1}^{Q} b_{nq}\, \psi_q(x)
$$

The $\sigma_j$ are the six linear stretch fields, and the $\psi_q$ are the warp.

**Metric.** Orthogonality is defined over the atoms, with a weight $m_i$ per atom, for example its number of electrons:

$$
\langle \phi, \phi' \rangle = \sum_i m_i\, \phi(x_i)\cdot\phi'(x_i)
$$

**Moving average.** The kernel uses distance between atoms of the common structure and nothing else:

$$
S_{ij} = \exp\!\left( -\lVert x_i - x_j\rVert^2 / 2 r_c^2 \right)
$$

**Basis.** Let $M$ hold the weights, let $A$ hold the three translations, three rotations and six stretch fields, and let $\Pi$ project orthogonally to $M^{1/2}A$. The warp fields are the leading eigenvectors of

$$
\Pi\, M^{1/2} (S \otimes I_3)\, M^{1/2}\, \Pi\; v_q = \lambda_q v_q, \qquad \psi_q = M^{-1/2} v_q
$$

The resulting set has these properties ✓:

- the stretch and warp fields are orthogonal to each other and to rigid motion, so none of the three can stand in for another in the coordinates;
- $\lambda_q$ orders the warp from smooth to rough;
- bonds, angles, contacts and energies play no part.

One modelling choice remains, the length $r_c$ with the cut-off $Q$. It sets how fine a warp can be seen. Results are to be reported for several values.

Neighbouring $\lambda_q$ can lie close together, and single $\psi_q$ are then arbitrary up to a rotation. The $\psi_q$ are therefore a coordinate system. The components to be interpreted are learned from the crystals (section 3).

## 3. Shared components

Collect the coefficients of crystal $n$ in $c_n = (e_n, b_n, a_n)$, with $a_n$ the density coefficients. Their mean is zero, since a common displacement belongs to the common structure. One distribution serves the series:

$$
c_n \sim \mathcal{N}(0, \Sigma)
$$

$$
\Sigma_{bb} = C C^{\top} + \kappa^2 \Lambda
$$

The columns of $C$ are the shared warp components, in the $\psi$ basis. Put back on the atoms, and ordered by variance, they are the series of vector fields to look at. The second term, with $\Lambda = \mathrm{diag}(\lambda_q)$, is the warp that belongs to one crystal alone. The stretch block has its own broad variance, so the smoothing prior of the warp cannot shrink it. A block between stretch and warp, or between displacement and density, is added when the series is long enough to determine it. Six crystals are too few.

## 4. The likelihood

Every crystal keeps its full intensity likelihood, with its own scale, solvent, $D$ and $\sigma_\Delta$, collected in $\theta_n$. The coefficients are integrated out:

$$
L_n = \int p\left( I_n \mid x, c_n, Q_n, t_n, \theta_n \right)\, \mathcal{N}( c_n; 0, \Sigma )\, \mathrm{d}c_n
$$

Let $\ell_n(c)$ be the intensity log-likelihood of crystal $n$, maximised over its pose and scale. Let $\hat c_n$ be the mode of $\ell_n(c) - \tfrac12 c^{\top}\Sigma^{-1}c$, and let $H_n$ be the negative Hessian of $\ell_n$ there, after elimination of pose and scale. Laplace's approximation gives

$$
\log L_n \approx \ell_n(\hat c_n) - \tfrac12\, \hat c_n^{\top} \Sigma^{-1} \hat c_n - \tfrac12 \log\det\left( I + \Sigma H_n \right)
$$

The last term is absent from the present calculation. It charges for the freedom of the warp and makes $\Sigma$ and $r_c$ estimable from the likelihood. Integrating pose and scale as well adds a term $-\tfrac12\log\det(R_n^{\top}W_nR_n)$, with $R_n$ their derivatives and $W_n$ the weights of the reflections. In the linear, Gaussian case the expression equals the dense form exactly ✓. That form shows what the integration does to the covariance of a crystal:

$$
V_n = v_n W_n^{-1} + J_n\, \Sigma\, J_n^{\top}
$$

Here $J_n$ holds the derivatives with respect to stretch, warp and density coefficients, and $v_n$ is the dispersion of the crystal.

**The series.**

$$
\mathcal{L} = \sum_{n} \log L_n - w_r E_r(x)
$$

Restraints act once, on the common structure $x$. The displacement fields carry none. Given $x$, the basis and $\Sigma$, crystals are independent and their likelihoods multiply. All coupling passes through those shared quantities.

**What this assumes.** Independence given the shared quantities is itself an assumption. The cyclophilin crystals resemble one another beyond movement by 0.0439 per reflection, spread evenly through the cell, and 6U5C and 6U5D from one study lean on each other. Errors common to one study, or the weighting of the common structure, could cause this. If the resemblance survives the new fit, a term per study is needed.

## 5. Estimating the components

With $P_n = (H_n + \Sigma^{-1})^{-1}$ the uncertainty of the coefficients, the covariance is updated as

$$
\Sigma \leftarrow \frac1N \sum_n \left( \hat c_n \hat c_n^{\top} + P_n \right)
$$

followed by the fit of $C$ and $\kappa$. The present modes use the first term alone. In a synthetic series with weak data and true variances from 1.0 down to 0.02, best values from one pass under a fixed prior reorder the components: the largest variance, 1.0, comes back as 0.23, and the smallest, 0.02, as 0.20. With the second term they return as 1.05 and 0.02, and the four between them keep their order ✓.

## 6. Which motion is evidence

The basis is restraint-free, and the prior $\Sigma$ can still fill directions the data leave open. Its influence is measured. Let $\gamma_{nj}$ be the eigenvalues of

$$
\Sigma^{1/2} H_n \Sigma^{1/2}
$$

The share of the information that comes from the data in direction $j$ of crystal $n$ is

$$
\frac{\gamma_{nj}}{1 + \gamma_{nj}}
$$

A share near one means the data determine that direction. A share near zero returns the prior, and no motion is read from it. $H_n$ is in general not diagonal in the $\psi$ basis, so the comparison is made along these eigenvectors and then carried over to the components.

A high share shows that the data could see a motion. Whether it is present is decided on data left out: gain on crystals and reflections outside the fit, against random fields drawn from the same basis.

## 7. The unit cell as a check

The recorded cell enters only through $O_n$. The change of the lattice relative to a reference crystal, turned into the molecular frame, is

$$
\varepsilon_n = Q_n^{\top}\, \mathrm{sym}\left( O_n O_0^{-1} - I \right) Q_n
$$

It is compared with the stretch found inside the molecule and is not used in the fit. If molecular strain drives the lattice, the two agree. In the present cyclophilin fit the strain follows the cell with a correlation of 0.75 and a slope of 0.55 over the three axes.

Disagreement has several readings: a molecule that turns or shifts in its packing changes the cell without stretching, a recorded cell can be wrong, and the warp can absorb what belongs elsewhere. The comparison is a prompt to look further.

## 8. Order of work

1. **Four atoms.** The integral can be computed exactly there. A static structure must return zero spread, and the imposed shear of 0.055 Å must return at its size, with Laplace and exact integration side by side.
2. **Rigid molecule, changed cells.** Simulated from the cyclophilin model with the six real cells and orientations. Stretch and warp must return zero.
3. **Cyclophilin A.** Refit with internal coordinates, the new basis and the integrated likelihood. Compare the shared components with the present two modes, and the held-out gains with 0.0178 for strain and 0.0048 for the modes.
4. **Mac1 or the main protease series.** Enough crystals to estimate $\Sigma$, and cells that vary more.

## Open

- Weight per atom in the metric: electrons, or one per atom.
- Warp on all atoms, or on residues moved as units as now.
- Whether $\kappa$ is common to all crystals or set per crystal.
- Bulk solvent follows the displaced molecule. Its derivative is left out at present.
