# A low-rank B field beside the warp, Mac1 at 2.5 Å

28 December 2026. Decided by the author: a perturbation field for the B values built like the one for the coordinates, multiplicative, positive, multi-scale, and density last with a high bar.

## Model

$$
B_{ni} = B_i\, \exp\bigl(\beta_n(x_i)\bigr)
$$

$$
\beta_n(x) = \sum_{k=1}^{3} b_{nk}\, \chi_k(x)
$$

The $\chi_k$ are shared scalar fields on the same Sobol points and levels as the warp (20, 14 and 10 Å, 2.5 points per length). To first order

$$
\Delta F_n(h) = -\frac{s^2}{4} \sum_i B_i\, \beta_n(x_i)\, f_i\, e^{-B_i s^2/4}\, e^{2\pi i\, s\cdot x_i}
$$

The fields are orthogonal over the atoms to a common factor on all B and to a common B added to all, which stay with the overall terms. The difference between the two molecules has a number of its own.

Order: scale and overall B, rigid motion, stretch, warp, B field. These converge without density. Three density components are then added with all fields frozen, orthogonal to every column before them.

## Checks

First-order columns agree with exact structure factors (slope 1.000 to 1.003, r 0.998). For changes of 20% rms the first-order form is off by 6 to 10%; the fitted changes are 1.8% rms, with 27% as the largest single value. In the data, B columns overlap with displacement columns at the level of chance (0.04).

## Results

Mean gain per reflection on held-out crystals, six splits, one draw.

| Layer | Gain | Improved |
|---|---|---|
| Rigid motion | 0.0501 | 34/34 |
| Stretch | 0.0229 | 33/34 |
| Warp fields 1, 2, 3 | 0.0116, 0.0057, 0.0027 | 33, 33, 31 |
| B difference between molecules | 0.0019 | 27/34 |
| B fields 1, 2, 3 | 0.0110, 0.0033, 0.0010 | 31, 28, 31 |
| Three random B fields instead | 0.0009 | 20/34 |
| Density components 1, 2, 3 | 0.0968, 0.0554, 0.0491 | 34, 32, 33 |
| Three random density components instead | -0.0003 | 9/34 |

- **B field.** All three together improve every crystal (0.0153, 34/34). With density in the model the gain is 0.0304 (34/34).
- **Stability.** The planes from the splits overlap with the full fit by 0.96 to 1.00 for the B fields and 0.94 to 1.00 for the warp, where the fit without B fields gave 0.72 to 0.97. Two draws agree to 1.0000.
- **Where.** Field 1 sits in molecule B: residues 98 and 99 pass the limit for searching all residues. For the three fields together B98 to B100, B104 and B132 to B134 pass. These are the Lys102 loop (p < 0.001) and the Ile131 loop (p < 0.001) of Correy et al. 2022. Field 2 is A3, A4 and A6. In molecule A neither loop stands out, and the Phe156 loop does so in neither molecule.
- **Shares.** Movement 0.093, B 0.017, density 0.207 of 0.318. Movement and B take 35%. The variance of the density components falls by a third against the previous fit (1.75 against 2.65 in units of 1e-4). They pass the bar set by random components.
- **One pattern over the crystals.** Warp, B field and density order the crystals in the same way (principal cosines 0.95 to 1.00, chance 0.64, 0.40, 0.21). Warp field 1 follows the fitted amount and B of the bulk solvent (r 0.90, 0.90) and cell length c (-0.68).

## Reading and limits

The shared pattern points to one common cause, and the link with the solvent terms makes hydration a candidate. Ordered waters keep their positions and B values in this model, and the solvent mask is fixed, so part of the density may be solvent that changes with the protein. The random components set a low bar, since random directions predict nothing by construction. A stricter one would ask each component to be explained by no model of the solvent.
