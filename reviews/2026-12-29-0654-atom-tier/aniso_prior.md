# The ensemble as a directional restraint: shape from the fields, scale from the data

29 December 2026. Put by the author: "I wonder if we can use the cumulative warp directions per atom as restraints in which the atoms move but still use a geometric weight based approach to keep the model reasonable."

## Why the span carries nothing

With four shared fields each atom receives four displacement vectors in three dimensions, so the fields generically span the whole space at every atom. Measured on the fitted 34-crystal series, the per-atom covariance

$$C_i = \sum_k \mathrm{var}_n(a_{nk}) \, v_k(x_i) v_k(x_i)^{\mathsf{T}}$$

has rank 3 at all 2542 atoms. A projector onto the warp directions is therefore the identity, and a restraint built from the span alone restrains nothing. The information is in the magnitudes.

## The magnitudes are strongly anisotropic

| Eigenvalue ratio | 5th | 25th | 50th | 75th | 95th |
|---|---|---|---|---|---|
| largest over smallest | 5.97 | 15 | 30.8 | 78 | 379 |
| largest over middle | 1.46 | 2.39 | 4.02 | 7.18 | 18.1 |

At a typical atom one direction is thirty times cheaper than another, so a directional restraint has real purchase.

## The scale has to be freed

The displacement this prior permits, taken with the fitted field variances, is an rms of 0.0070 Å at the median, 0.0039 to 0.0142 Å between the 5th and 95th percentiles. Individual atom refinement moves atoms by 0.05 to 0.3 Å. Used as it stands the prior would hold the model tighter than any restraint library.

So the prior is split: $C_i$ normalised to unit trace supplies the direction, and one inferred variance supplies the magnitude, estimated as the field variances already are. The ensemble says where an atom may move and the data say how far.

## What geometric restraints still cover

A directional prior does not prevent a steep field gradient from stretching a bond. Bond lengths and angles restrained to the starting model's own values constrain the local internal coordinates the prior cannot see, so both terms belong and they do different work.
