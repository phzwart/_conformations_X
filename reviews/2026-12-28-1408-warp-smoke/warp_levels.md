# A fourth warp level: real, and redundant

29 December 2026. Asked by the author, after asking what the finest level was: "Can we go down one level more?"

## The level

The smoothing lengths are a geometric sequence, $20 \cdot 2^{-l/2}$, so the existing three are 20, 14.14 and 10 Å and a fourth is 7.07 Å. Sobol points sit at 2.5 per smoothing length, about 4 Å apart at the finest existing level.

Resolution does not stand in the way: a 7 Å displacement field modulates structure factors well inside the 2.5 Å the warp is fitted at. The multiplicative B fields sit on the same points and the same levels, so a finer warp level competes with the layers already in the model for the same signal.

## Held-out score, three levels against four

Averaged over the 34 crystals, one fold left out at a time, draw 0, KW = 4.

| Layer | Three levels | Four levels | Change | Better in |
|---|---|---|---|---|
| stretch | 1.9328 | 1.9338 | +0.0010 | 19 of 34 |
| warp 1 | 1.9396 | 1.9429 | +0.0034 | 22 of 34 |
| warp 2 | 1.9452 | 1.9504 | +0.0051 | 25 of 34 |
| warp 3 | 1.9475 | 1.9537 | +0.0062 | 28 of 34 |
| warp 4 | 1.9484 | 1.9556 | +0.0071 | 29 of 34 |
| random 4 | 1.9328 | 1.9336 | +0.0008 | 17 of 34 |
| density, warp 4 | 2.1918 | 2.1901 | -0.0017 | 15 of 34 |
| density alone | 2.0513 | 2.0339 | -0.0174 | 3 of 34 |

The displacement layers improve, and the improvement grows with each field added, reaching 29 of 34 crystals. The random-field control gains 0.0008 and helps in 17 of 34, so this is a description of something real rather than an effect of parameter count.

The density components then return the gain. At the complete model the four-level fit is worse by 0.0017 and better in 15 of 34; the density components on their own are worse by 0.0174 and better in 3 of 34.

Field sizes continue to decay, 0.161, 0.126, 0.088 and 0.057 Å, and the fourth level is as well determined as the other three, resolved share 1.12 against 1.13, 1.10 and 1.16. It is neither noise nor badly conditioned.

## Status

Three levels stand, now for a measured reason. A fourth level improves the displacement description and leaves the complete model no better, taking from the density layer what it adds to the warp.

One practical note for anyone repeating this: the number of levels is wired into the fitting code as a literal in three places, not only into the field construction.
