# Code behind the tables, figures and numbers

Every table, figure and quoted number in the paper is produced by a script in this repository.
This file says which script produces what, so any value can be regenerated and checked.

## What is here and what is not

The code is here; the data is not. Two things have to be in place before anything in this folder
runs:

- **The deposited Mac1 datasets**, about 438 MB: one folder per crystal under `data/`, each holding
  the original intensities and the refined model, with `ids.json` naming the crystals used. The
  crystals come from the SARS-CoV-2 Nsp3 macrodomain fragment screen; the accessions are in the
  data-availability statement.
- **phridge**, which carries the structure-factor engine, the gradients, the bulk-solvent model and
  the likelihood targets. Fitted at `https://github.com/phzwart/phridge`, `main` at `9fe781b`.
  `mac.py` expects it alongside, and the path is set at the top of that file.

Point `MAC1_DIR` at the working copy that holds `data/` and `d2.5/`. Every script defaults that to
its own folder, so a copy of this folder with the data beside it runs as it stands.

The per-crystal derivative columns under `d2.5/bf/` are a cache of about 634 MB, rebuilt by `bf.py`
rather than stored. The first run of any fitting script builds them, which takes hours; everything
that only scores or summarises reads the cache and takes seconds.

## The chain

    mac.py    data, symmetry, structure factors and their derivatives, through phridge
    iw.py     the measurement geometry and the Sobol centres
    lr.py     the displacement and modifier field basis, orthogonalised against rigid motion and strain
    bf.py     the warp-plus-modifier fit, the fold protocol and the held-out scoring

Each layer imports the one above it. Scripts whose name begins with an underscore are analyses that
read a fit; the others fit.

## Tables

| In the paper | Script | Notes |
|---|---|---|
| Low-rank model of the Mac1 ground-state crystals | `_tab1.py` | both rows, the two reflection partitions, the median gain and the count; also the paired difference between the rows |
| The restrained row's coefficients | `_prior.py` | the field coefficients integrated out under the fitted prior |
| Layers of the deformation scored on held-out crystals | `_layers.py` | every row of the table, the replacement rows included |

## Figures

| Figure | Script |
|---|---|
| The urea toy: refinement, difference maps and the fitted field | `../../figures/fig1_urea.py`, with the simulation and the gradient maps in `../toy/` |
| The shared fields of the Mac1 series | `../../figures/fig2_mac1_fields.py` |
| The shared deformation against independently refined models | `../../figures/fig3_refined_overlap.py` |
| Held-out evidence on the displacement rank | `../../figures/fig5_rank_components.py`, from the curves `_rankcurve.py` writes |

## Numbers in the text

| What it supports | Script |
|---|---|
| The shared fields: principal cosines, per-residue amplitudes, field sizes, the agreement between the two copies | `bfsum.py` |
| The cosine with independently refined models and its permutation null, quoted in the abstract | `../../figures/fig3_refined_overlap.py` |
| The displacement rank: the eight-component fits, both partitions, and the held-out comparison against rank three | `_k8.py`, `_tab8.py`, `_rank8.py`, `_rankcurve.py` |
| The gain in the currency of R: where R-free takes its optimum, whether the split is reproducible, and what drives it | `_sens.py`, `_sensfig.py`, `_argmin.py`, `_argmin_grid.py`, `_slopes.py`, `_rsign.py`, `_mech.py` |
| Where each statistic places its weight | `_weights.py` |
| The delete-one-fold jackknife of the common mean | `_wob.py` |
| Leave-one-crystal-out against the fold protocol | `_loo.py` (the refits), `_loocmp.py` (the comparison) |
| The randomised-displacement control | `warprand.py` |
| Bulk solvent carried with the protein | `ms.py`, `mw.py` |
| The coefficients and shared fields published with the paper | `_export.py` |

## Reproducing a number

    export MAC1_DIR=/path/to/working/copy
    python3 code/mac1/_layers.py

Scripts that only read the cache (`_layers.py`, `_rank8.py`, `_rankcurve.py`, `_argmin_grid.py`,
`_slopes.py`, `_mech.py`, `_loocmp.py`) need neither gemmi nor torch and return in seconds. The
fitting scripts need both, and phridge.
