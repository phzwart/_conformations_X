# The warp in the molecule's own frame, and one likelihood for the series

Note, 28 December 2026. Starting point: the appendices "Displacement fields and local frames" and "Worked example: cyclophilin A" on `review/2026-12-27-2235-warp-theory` (commit `fceecce`). Nothing in the paper or in the calculations is changed by this note. The equations marked ✓ are checked on synthetic data in `checks.py`.

## Decisions

1. Stretch and warp are written in internal coordinates of the molecule. Rotation and translation then carry the molecule into each crystal, so the fields keep their meaning when unit cells differ slightly.
2. All strain is molecular. The unit cell is an outcome of it, and the model has no lattice-strain term.
3. The stretch stays, as the linear part of the displacement field.
4. The warp is a vector field written as a series, so that its components can be inspected one by one.
5. The basis of that series is orthogonal and explicitly free of restraints. Normal modes of the protein are excluded. Moving averages over the known atoms are acceptable.
6. The warp is integrated out of the likelihood of every crystal.
7. The warp is a Gaussian process carried by Sobol points in the internal coordinates of the molecule. Each point has a plain vector with an $x$, $y$ and $z$ component. Neural fields are set aside.
8. Basis fields and expansion coefficients are refined separately, with splits of the crystals.
9. A field has to hold up against several random splits and several draws of the Sobol points.
10. The spread of fields that data and prior hold equal is reported apart from the uncertainty.
11. Reading the warp as a flow, and ordering the crystals along a path, come at a later stage.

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
u_n(x) = \sum_{j=1}^{6} e_{nj}\, \sigma_j(x) + w_n(x)
$$

The $\sigma_j$ are the six linear stretch fields, and $w_n$ is the warp.

**Metric.** Orthogonality is defined over the atoms, with a weight $m_i$ per atom, for example its number of electrons:

$$
\langle \phi, \phi' \rangle = \sum_i m_i\, \phi(x_i)\cdot\phi'(x_i)
$$

**Control points.** Sobol points (Sobol', 1967) fill the box around the molecule evenly, and those inside the protein mask are kept: $g_1,\dots,g_P$, within a few ångström of an atom. They are fixed in the molecular frame, so every crystal uses the same set. The sequence is nested, and a finer set contains the coarser one. Each point carries a vector:

$$
v_p = ( v_{px}, v_{py}, v_{pz} )
$$

**Carrying the vectors to the atoms.** The kernel uses distance and nothing else:

$$
k(x, x') = \exp\left( -\lVert x - x'\rVert^2 / 2 r_c^2 \right)
$$

$$
w(x) = \Pi \sum_{p,q} k(x, g_p)\, (K_{gg}^{-1})_{pq}\, v_q
$$

Here $K_{gg}$ is the kernel between the points, and $\Pi$ removes rigid motion and the six stretch fields over the atoms, in the metric above. This is interpolation from landmarks, as with thin-plate splines (Bookstein, 1989), and the mean of a sparse Gaussian process whose inducing points are the $g_p$ (Titsias, 2009). The field has these properties:

- it is linear in the $v_p$, so the perturbative form is kept;
- it is orthogonal to rigid motion and stretch ✓;
- the same kernel serves $x$, $y$ and $z$, so the orientation of the axes has no effect;
- tangents and curvature follow by differentiating the kernel, and need no parameters;
- bonds, angles, contacts and energies play no part.

**How many points.** The spacing has to match $r_c$. For cyclophilin A, with a volume near 22 000 Å$^3$ and $r_c$ = 7 Å, one point per $r_c^3$ gives about 64. In the synthetic check, on a ball of that volume, 120 points were needed before the choice of points stopped mattering (section 6). The cost grows with the cube of the number of points and is small at this size.

## 3. The series

**The parameters.** A free set of vectors per crystal would cost $3P$ parameters each time. The series shares the vectors and leaves each crystal a few numbers:

$$
w_n(x) = \sum_{k=1}^{K} \alpha_{nk}\, \phi_k(x) + \delta_n(x)
$$

$$
\phi_k(x) = \Pi \sum_{p,q} k(x, g_p)\, (K_{gg}^{-1})_{pq}\, V_{qk}
$$

Component $\phi_k$ is one vector field, given by a vector $V_{qk}$ at every control point. The number $\alpha_{nk}$ states how far crystal $n$ has moved along it. With 120 points and two components, 720 numbers are shared by the series and two belong to each crystal.

The shared vectors carry the same Gaussian-process prior, with covariance $K_{gg} \otimes I_3$. A short series cannot determine 720 free numbers, and this prior keeps the effective number lower. The shares of section 6 are therefore reported for the shared fields as well.

The term $\delta_n$ is a Gaussian process of amplitude $\kappa$ on the same points, for warp that belongs to one crystal alone. It is integrated out, and it stops a peculiarity of one crystal from being forced into a shared component.

**Fixing the freedom.** The product of coefficients and fields has a free rotation, scale and sign. The $\phi_k$ are taken orthonormal over the atoms and ordered by variance, and the coefficients have zero mean over the crystals, since a common displacement belongs to the common structure.

**The distribution.** Collect the coefficients of crystal $n$ in $c_n = (e_n, v_n, a_n)$: stretch, control-point values of the warp, and density.

$$
c_n \sim \mathcal{N}(0, \Sigma)
$$

$$
\Sigma_{vv} = V\, \Psi\, V^{\top} + \kappa^2\, K_{gg} \otimes I_3
$$

$\Psi$ is the diagonal matrix of the variances of the $\alpha_{nk}$. Stretch has its own broad variance, so the smoothing prior cannot shrink it. Blocks between stretch and warp, or displacement and density, are added when the series is long enough to determine them. Six crystals are too few.

**Learning the fields and the coefficients apart.**

1. Draw a split of the crystals and a set of Sobol points.
2. On the first part, learn the common structure, $V$, $\Psi$ and $\kappa$.
3. Freeze them. On the crystals of the second part, fit pose, scale, stretch and $\alpha$ from half of the reflections.
4. Score on the other half, then exchange the halves.
5. Compare with random fields drawn from the same prior and treated alike.
6. Repeat over splits and draws.

$K$ grows from zero, one component at a time, as long as the crystals left out gain. Six crystals allow six splits of five and one, or ten of three and three, so each split is thin.

**Proposed order, to be discussed.** Displacement first: stretch and warp, with what remains held by the error variances of each crystal. Density components are added once the warp has passed the tests above. A change of occupancy can pass for movement in that first stage, so its fields are read as provisional.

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

followed by the fit of $V$, $\Psi$ and $\kappa$. The present modes use the first term alone. In a synthetic series with weak data and true variances from 1.0 down to 0.02, best values from one pass under a fixed prior reorder the components: the largest variance, 1.0, comes back as 0.23, and the smallest, 0.02, as 0.20. With the second term they return as 1.05 and 0.02, and the four between them keep their order ✓.

## 6. Which motion is evidence

The basis is restraint-free, and the prior $\Sigma$ can still fill directions the data leave open. Its influence is measured. Let $\gamma_{nj}$ be the eigenvalues of

$$
\Sigma^{1/2} H_n \Sigma^{1/2}
$$

The share of the information that comes from the data in direction $j$ of crystal $n$ is

$$
\frac{\gamma_{nj}}{1 + \gamma_{nj}}
$$

A share near one means the data determine that direction. A share near zero returns the prior, and no motion is read from it. $H_n$ mixes the coefficients, so the comparison is made along these eigenvectors and then carried over to the components.

A high share shows that the data could see a motion. Whether it is present is decided on data left out: gain on crystals and reflections outside the fit, against random fields drawn from the same basis.

**Resolved and unresolved.** A direction counts as resolved when the data contribute more than the prior, a share above one half. The rest is reported as unresolved. All directions stay in the fit, where the prior already holds the weak ones back. Removing them per crystal would give each crystal a basis of its own and break the comparison between them.

### Spread and uncertainty

Fields are compared at the atoms, because the vectors at the control points change meaning with every draw. Three sources of variation are kept apart.

| Source | How it is seen | What it says |
|---|---|---|
| Position and number of the points | new Sobol draws, same data | whether the points are dense enough |
| What data and prior hold equal | posterior spread along unresolved directions; change with $r_c$ and $\kappa$ | ambiguity |
| Which crystals were measured | random splits | sampling variation |

The first source is numerical, and it vanishes when points are added. Synthetic data, field of unit size, eight draws ✓:

| Observations | Points | Spread over draws | Posterior spread, one draw | Error against truth |
|---|---|---|---|---|
| 60 | 15 | 0.42 | 0.27 | 0.85 |
| 60 | 60 | 0.08 | 0.50 | 0.69 |
| 60 | 120 | 0.01 | 0.55 | 0.69 |
| 1000 | 15 | 0.41 | 0.07 | 0.62 |
| 1000 | 60 | 0.11 | 0.13 | 0.23 |
| 1000 | 120 | 0.03 | 0.16 | 0.18 |

With 60 observations and 120 points the draws agree to 0.01 while the field is wrong by 0.69. Agreement between draws is thus required, and it is no evidence that a field is right. With few points the posterior spread is too small as well. The ambiguity shows in the posterior spread once the points are dense enough, and in the change with $r_c$ and $\kappa$.

The separation of what the data cannot distinguish from sampling error is established. Partial identification reports the set of values that data and assumptions allow (Manski, 1990). Breiman (2001) described the many models that fit equally well.

## 7. The unit cell as a check

The recorded cell enters only through $O_n$. The change of the lattice relative to a reference crystal, turned into the molecular frame, is

$$
\varepsilon_n = Q_n^{\top}\, \mathrm{sym}\left( O_n O_0^{-1} - I \right) Q_n
$$

It is compared with the stretch found inside the molecule and is not used in the fit. If molecular strain drives the lattice, the two agree. In the present cyclophilin fit the strain follows the cell with a correlation of 0.75 and a slope of 0.55 over the three axes.

Disagreement has several readings: a molecule that turns or shifts in its packing changes the cell without stretching, a recorded cell can be wrong, and the warp can absorb what belongs elsewhere. The comparison is a prompt to look further.

## 8. Order of work

1. **Four atoms.** The integral can be computed exactly there. A static structure must return zero spread, and the imposed shear of 0.055 Å must return at its size, with Laplace and exact integration side by side.
2. **Rigid molecule, changed cells.** Simulated from the cyclophilin model with the six real cells and orientations. Stretch and warp must return zero, for several draws of the points.
3. **Cyclophilin A.** Refit with internal coordinates, Sobol points and the integrated likelihood, over splits and draws. Compare the shared components with the present two modes, and the held-out gains with 0.0178 for strain and 0.0048 for the modes.
4. **Mac1 or the main protease series.** Enough crystals to estimate $\Sigma$, and cells that vary more.

## Open

- Weight per atom in the metric: electrons, or one per atom.
- Warp on all atoms, or on residues moved as units as now.
- Density components from the start, or after the warp has passed its tests.
- Stretch as six free numbers per crystal, or as part of the shared series.
- Whether $\kappa$ is common to all crystals or set per crystal.
- Bulk solvent follows the displaced molecule. Its derivative is left out at present.

## Later stage

The vectors at the control points can be read as velocities and integrated, which gives a flow without folding for large motions, as in diffeomorphic registration (Beg et al., 2005). Points, kernel and components carry over. Whether the crystals lie along one path in the space of the $\alpha_n$ is a question for that stage.

## References

- Beg, M. F., Miller, M. I., Trouvé, A. & Younes, L. (2005). Int. J. Comput. Vis. 61, 139–157.
- Bookstein, F. L. (1989). IEEE Trans. Pattern Anal. Mach. Intell. 11, 567–585. doi 10.1109/34.24792
- Breiman, L. (2001). Stat. Sci. 16, 199–231. doi 10.1214/ss/1009213726
- Manski, C. F. (1990). Am. Econ. Rev. 80, 319–323.
- Sobol', I. M. (1967). USSR Comput. Math. Math. Phys. 7, 86–112. doi 10.1016/0041-5553(67)90144-9
- Titsias, M. (2009). Proc. AISTATS, PMLR 5, 567–574.

Existence and titles were checked; the papers were cited from general knowledge and not reread.
