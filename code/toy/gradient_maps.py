"""Difference-map gradient maps for Figure 1(c), and the reason they are weighted.

Run from the repository root:

    python3 code/toy/gradient_maps.py

Why the weighting exists
------------------------
The difference-map coefficients are intensity residuals, (I_obs - I_ref)/sigma(I). An intensity is the
square of an amplitude, so to first order a change in intensity is about 2|F| times the change in
amplitude that produced it. A map synthesised straight from the intensity residual is therefore the
amplitude difference multiplied reflection by reflection by roughly 2|F|, which tilts it towards the
strong reflections and away from the shape of the real displacement.

Dividing by 2|F| undoes that, and blows up where |F| is small. The stable form is the Wiener weight

    w_h = |F_h| / (|F_h|^2 + lam),      lam = WIENER * mean(|F|^2),

applied to the leading component after the decomposition, which is |F|^-1 where the reflection is
strong and rolls off to zero where it is weak.

This script does not assert that. It builds both maps, the unweighted one and the weighted one, and
scores each against the difference map the planted motion actually produces, so the justification is a
number the reader can reproduce. It then reads the displacement from the gradient of the map against
the curvature of the reference density, and reports how that compares with the planted motion.

Outputs, written beside the script in gradient_maps_out/:
    maps.npz        grid, the two candidate maps per arm, and the true difference map
    shifts.json     the per-atom displacement from each candidate, and the scores
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from urea import svec, sf, ZEL                                    # noqa: E402
from ureago import X0, CELL, H, B0, NOISE, Ical, W1, W2, SD1      # noqa: E402
import ureares                                                    # noqa: E402
from ureares import Iof, REF_OFF                                  # noqa: E402

NSET = 2000          # crystals per arm, as the paper states
AMP = 3.3            # scales the planted mode to 0.198 A rms per atom
MODE = W2            # the planted rock; W1 is the breathing mode
WIENER = 0.10        # lam as a fraction of the mean |F|^2
SEED = 11
GRIDN, HALF = 120, 1.75
OUT = HERE / "gradient_maps_out"


def arm(plant, seed, nset=NSET, amp=AMP):
    """Intensities for one arm, and the reference the whole campaign is measured against.

    No refinement happens here. The difference maps need the observations alone, so the 2000 least
    squares fits that the coordinate panel needs are not repeated.
    """
    rng = np.random.default_rng(seed)
    Xr = X0 + rng.normal(0, REF_OFF, (4, 2))          # one misspecified reference for both arms
    sig = NOISE * Iof(X0).mean()
    a = rng.normal(0, SD1, nset) * amp
    if not plant:
        a = a * 0.0
    I = np.empty((nset, len(H)))
    for i in range(nset):
        I[i] = Iof(X0 + (a[i] * MODE).reshape(4, 2)) + rng.normal(0, sig, len(H))
    return I, sig, Xr, a


def leading(I, sig, Xr):
    """Leading right singular vector of the centred stack of intensity residuals."""
    Y = (I - Iof(Xr)) / sig
    Y = Y - Y.mean(0)
    u, s, vt = np.linalg.svd(Y, full_matrices=False)
    return vt[0] * s[0], (s**2 / (s**2).sum())[:3]


def wiener(Xr, lam_frac=WIENER):
    """w = |F| / (|F|^2 + lam): the inverse of the 2|F| factor, rolled off where |F| is small."""
    F2, _, _, _ = sf(H, Xr, ZEL, CELL, B0, phase=True)
    Fm = np.sqrt(F2)
    lam = lam_frac * F2.mean()
    return Fm / (F2 + lam), Fm


def synth(comp, Xr, n=GRIDN, half=HALF):
    """Carry a reciprocal-space component to a real-space map along the reference phases."""
    _, _, ph, _ = sf(H, Xr, ZEL, CELL, B0, phase=True)
    c = comp * np.exp(1j * ph)
    S = svec(H, CELL)
    g = np.linspace(-half, half, n)
    P = np.stack(np.meshgrid(g, g, indexing="xy"), -1).reshape(-1, 2) + X0.mean(0)
    m = 2 * np.real(np.exp(-2j * np.pi * (P @ S.T)) @ c)
    return g, m.reshape(n, n)


def shift_from(comp, Xr, at):
    """Displacement per atom: minus the inverse curvature of the reference density times the map
    gradient, both evaluated analytically at the atom rather than interpolated off the grid."""
    F2, _, ph, _ = sf(H, Xr, ZEL, CELL, B0, phase=True)
    S = svec(H, CELL)
    cm = comp * np.exp(1j * ph)                    # the difference map's coefficients
    cr = np.sqrt(F2) * np.exp(1j * ph)             # the reference density's coefficients
    out = np.zeros((len(at), 2))
    for k, x in enumerate(at):
        e = np.exp(-2j * np.pi * (S @ x))
        grad = 2 * np.real((cm * e)[:, None] * (-2j * np.pi * S)).sum(0)
        hess = -8 * np.pi**2 * np.real(((cr * e)[:, None, None] * (S[:, :, None] * S[:, None, :])).sum(0))
        out[k] = -np.linalg.solve(hess, grad)
    return out


def corr(a, b):
    a = np.asarray(a, float).ravel(); b = np.asarray(b, float).ravel()
    return float(np.corrcoef(a - a.mean(), b - b.mean())[0, 1])


def cosine(a, b):
    a = np.asarray(a, float).ravel(); b = np.asarray(b, float).ravel()
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))


def main():
    OUT.mkdir(exist_ok=True)
    ureares.NSET = NSET
    planted = (AMP * SD1 * MODE).reshape(4, 2)
    print("planted mode: %.4f A rms per atom over %d crystals per arm\n"
          % (np.sqrt((planted**2).sum(1).mean()), NSET))

    store, rows = {}, {}
    for name, plant in (("none", False), ("rock", True)):
        I, sig, Xr, a = arm(plant, SEED)
        comp, shares = leading(I, sig, Xr)
        w, Fm = wiener(Xr)

        # the difference map the planted motion actually makes, as amplitudes
        F_moved = np.sqrt(sf(H, X0 + planted, ZEL, CELL, B0)[0])
        F_rest = np.sqrt(sf(H, X0, ZEL, CELL, B0)[0])
        g, true_map = synth(F_moved - F_rest, Xr)

        g, raw_map = synth(comp, Xr)                 # straight from the intensity residual
        g, wgt_map = synth(comp * w, Xr)             # after the Wiener weight

        c_raw, c_wgt = corr(raw_map, true_map), corr(wgt_map, true_map)
        u_raw = shift_from(comp, Xr, X0)
        u_wgt = shift_from(comp * w, Xr, X0)
        print("%s arm: leading shares %s" % (name, np.round(shares, 3).tolist()))
        print("   map against the true difference map:  unweighted %+.3f   weighted %+.3f"
              % (c_raw, c_wgt))
        print("   displacement against the planted motion: unweighted %+.3f   weighted %+.3f"
              % (cosine(u_raw, planted), cosine(u_wgt, planted)))
        if not plant:
            print("   (nothing is planted in this arm, so that direction is noise and its"
                  " agreement carries no meaning; the leading shares above are the test)")
        store["%s_raw" % name] = raw_map; store["%s_wgt" % name] = wgt_map
        store["%s_true" % name] = true_map
        rows[name] = dict(shares=[float(x) for x in shares],
                          map_corr_unweighted=c_raw, map_corr_weighted=c_wgt,
                          shift_cos_unweighted=cosine(u_raw, planted),
                          shift_cos_weighted=cosine(u_wgt, planted),
                          shift_unweighted=u_raw.tolist(), shift_weighted=u_wgt.tolist())
    store["grid"] = g
    np.savez_compressed(OUT / "maps.npz", **store)
    rows["settings"] = dict(nset=NSET, amp=AMP, wiener=WIENER, seed=SEED,
                            grid=GRIDN, half=HALF, reflections=len(H))
    json.dump(rows, open(OUT / "shifts.json", "w"), indent=1)
    print("\nwrote %s" % (OUT / "maps.npz"))
    return rows


if __name__ == "__main__":
    main()
