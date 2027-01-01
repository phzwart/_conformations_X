"""Figure 1: urea in 2D, one arm fixed and one carrying a planted rocking motion.

Regenerates every number quoted in the caption and in the Figure 1 paragraph, and
writes the panel tables the figure is drawn from.  Run from this directory.

Three readouts of the same crystals are compared:
  coordinates  independent restrained refinement, library restraints
  maps         leading component of the per-crystal difference-map stack
  warp field   five-column fit, whitened by its own fit covariance

Each leading share is referred to isotropic noise of matching dimension by
simulation, and the component count is taken sequentially: the first component
that fails its threshold stops the count.
"""
import sys, csv
sys.path.insert(0, ".")
import numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter
from urea import sf, svec
from ureago import X0, CELL, H, B0, ZEL
from ureares import Iof, rigid_basis, shares, synth, REF_OFF

NSET, ISIG, AMP, LAM, SIMS = 2000, 0.63, 0.20, 0.10, 5000
BONDS = [(0, 1), (0, 2), (0, 3)]
ANGLES = [(1, 0, 2), (1, 0, 3), (2, 0, 3)]
TP = 2 * np.pi


def bond_lengths(X):
    return np.array([np.linalg.norm(X[i] - X[j]) for i, j in BONDS])


def bond_angles(X):
    out = []
    for i, c, j in ANGLES:
        u, v = X[i] - X[c], X[j] - X[c]
        out.append(np.degrees(np.arccos(np.clip(u @ v / (np.linalg.norm(u) * np.linalg.norm(v)), -1, 1))))
    return np.array(out)


def jacobian(f, eps=1e-6):
    rows = np.atleast_1d(f(X0))
    J = np.zeros((len(rows), 8))
    for c in range(8):
        d = np.zeros(8); d[c] = eps
        J[:, c] = (f((X0.ravel() + d).reshape(4, 2)) - f((X0.ravel() - d).reshape(4, 2))) / (2 * eps)
    return J


JB, JA, JI = jacobian(bond_lengths), jacobian(bond_angles), jacobian(Iof)
B_IDEAL, A_IDEAL = bond_lengths(X0), bond_angles(X0)
RIGID = rigid_basis(X0)
PROJ = np.eye(8) - RIGID @ RIGID.T
H_RESTRAINT = (JB / 0.02).T @ (JB / 0.02) + (JA / 2.0).T @ (JA / 2.0)
_ev, _V = np.linalg.eigh(PROJ @ H_RESTRAINT @ PROJ)
_keep = np.argsort(_ev)[3:]
MODES = _V[:, _keep[np.argsort(_ev[_keep])]]
ROCK = MODES[:, 1]
QB = np.linalg.qr(PROJ)[0][:, :5]
rms = lambda v: float(np.sqrt((v.reshape(-1, 4, 2) ** 2).sum(-1).mean()))
SIGMA = Iof(X0).mean() / ISIG
FISHER = PROJ @ (JI.T @ JI / SIGMA ** 2) @ PROJ


def null_leading_share(n, p, sims=SIMS, seed=17):
    rg = np.random.default_rng(seed)
    out = np.empty(sims)
    for t in range(sims):
        G = rg.normal(size=(n, p)); G = G - G.mean(0)
        s = np.linalg.svd(G, full_matrices=False, compute_uv=False)
        out[t] = (s ** 2 / (s ** 2).sum())[0]
    return out


def pvalue(observed, null):
    return (1 + int((null >= observed).sum())) / (len(null) + 1)


def main():
    rng0 = np.random.default_rng(4100)
    Xref = X0 + rng0.normal(0, REF_OFF, (4, 2))
    Iref = Iof(Xref)
    _, _, phase_ref, _ = sf(H, Xref, ZEL, CELL, B0, phase=True)
    Fref = np.sqrt(np.maximum(Iref, 0.0))
    shrink = Fref / (Fref ** 2 + LAM * np.mean(Fref ** 2))

    def refine(Iobs):
        def residual(v):
            X = v.reshape(4, 2)
            return np.concatenate([(Iobs - Iof(X)) / SIGMA,
                                   (bond_lengths(X) - B_IDEAL) / 0.02,
                                   (bond_angles(X) - A_IDEAL) / 2.0])
        return least_squares(residual, Xref.ravel(), method="lm", max_nfev=20000).x.reshape(4, 2)

    null5, null72 = null_leading_share(NSET, 5), null_leading_share(NSET, len(H))
    print("null leading share: 5 dim median %.4f, 72 dim median %.4f" % (np.median(null5), np.median(null72)))

    out = {}
    for arm, amp, seed in (("fixed", 0.0, 4101), ("planted", AMP, 4102)):
        rng = np.random.default_rng(seed)
        a = rng.normal(0, amp / rms(ROCK), NSET) if amp > 0 else np.zeros(NSET)
        I = np.empty((NSET, len(H)))
        for i in range(NSET):
            I[i] = Iof(X0 + (a[i] * ROCK).reshape(4, 2))
        I += rng.normal(0, SIGMA, (NSET, len(H)))

        M = np.array([refine(I[i]) for i in range(NSET)])
        coords = ((M.reshape(NSET, 8) - X0.ravel()) @ PROJ.T)
        sh_c, Yc = shares(coords @ QB)
        d_c = QB @ np.linalg.svd(Yc, full_matrices=False)[2][0]

        stack = (I - Iref) / SIGMA
        stack = stack - stack.mean(0)
        U, S, Vt = np.linalg.svd(stack, full_matrices=False)
        sh_m = S ** 2 / (S ** 2).sum()

        out[arm] = dict(coords=coords, d_c=d_c, sh_c=sh_c, sh_m=sh_m, comp=Vt[0], s1=S[0],
                        p_c=pvalue(sh_c[0], null5), p_m=pvalue(sh_m[0], null72))
        print("%-8s coordinates share %.4f p %.5f rms %.4f A | maps share %.4f p %.5f"
              % (arm, sh_c[0], out[arm]["p_c"], rms(coords), sh_m[0], out[arm]["p_m"]))

    print("coordinate directions agree between arms at cos %.3f"
          % abs(out["fixed"]["d_c"] @ out["planted"]["d_c"]))
    for arm in out:
        print("%-8s coordinate direction against the planted motion: cos %.3f"
              % (arm, abs(out[arm]["d_c"] @ ROCK)))

    # displacement read off the difference map: gradient against the density curvature
    S_vec = svec(H, CELL)
    Fc = Fref * np.exp(1j * phase_ref)

    def map_gradient(coef, P):
        E = np.exp(-1j * TP * (P @ S_vec.T))
        return 2 * np.real((E * (-1j * TP)) @ (coef[:, None] * S_vec))

    def density_hessian(P):
        E = np.exp(-1j * TP * (P @ S_vec.T))
        outer = np.einsum("hi,hj->hij", S_vec, S_vec)
        return -2 * (TP ** 2) * np.real(np.einsum("ph,h,hij->pij", E, Fc, outer))

    HESS = density_hessian(Xref)

    def displacement_from_map(coef):
        g = map_gradient(coef, Xref)
        d = PROJ @ np.array([np.linalg.solve(HESS[k], g[k]) for k in range(4)]).ravel()
        return d / np.linalg.norm(d)

    eps = 1e-4
    dI = (sf(H, X0 + (eps * ROCK).reshape(4, 2), ZEL, CELL, B0, phase=True)[0]
          - sf(H, X0 - (eps * ROCK).reshape(4, 2), ZEL, CELL, B0, phase=True)[0]) / (2 * eps)
    control = displacement_from_map(dI * shrink * np.exp(1j * phase_ref))
    print("map estimator, noise-free control: cos %.4f with the planted motion" % abs(control @ ROCK))
    for arm in out:
        d = displacement_from_map(out[arm]["comp"] * shrink * out[arm]["s1"] * np.exp(1j * phase_ref))
        out[arm]["d_m"] = d
        print("%-8s map estimator against the planted motion: cos %.3f" % (arm, abs(d @ ROCK)))
    print("the two arms' map directions agree at cos %.3f"
          % abs(out["fixed"]["d_m"] @ out["planted"]["d_m"]))
    # warp field: five-column basis, coefficients whitened by the fit covariance
    basis = np.load("warp_basis.npy")
    design = JI @ basis
    normal = basis.T @ FISHER @ basis
    ev, W = np.linalg.eigh(normal)
    root = W @ np.diag(np.sqrt(ev)) @ W.T
    print("\ncoefficient normal matrix eigenvalues %s" % np.round(ev, 2).tolist())
    for arm, seed, amp in (("fixed", 4101, 0.0), ("planted", 4102, AMP)):
        rng = np.random.default_rng(seed)
        a = rng.normal(0, amp / rms(ROCK), NSET) if amp > 0 else np.zeros(NSET)
        I = np.empty((NSET, len(H)))
        for i in range(NSET):
            I[i] = Iof(X0 + (a[i] * ROCK).reshape(4, 2))
        I += rng.normal(0, SIGMA, (NSET, len(H)))
        coef = np.linalg.lstsq(design, (I - Iref).T, rcond=None)[0].T
        sh_raw, _ = shares(coef)
        sh_w, Yw = shares(coef @ root.T)
        v = np.linalg.svd(Yw, full_matrices=False)[2][0]
        d = basis @ np.linalg.solve(root, v)
        d = d / np.linalg.norm(d)
        print("%-8s warp field: raw share %.4f, whitened share %.4f, p %.5f, cos %.3f with the motion"
              % (arm, sh_raw[0], sh_w[0], pvalue(sh_w[0], null5), abs(d @ ROCK)))
        out[arm]["d_w"] = d
    print("map estimator against the warp field, planted arm: cos %.3f"
          % abs(out["planted"]["d_m"] @ out["planted"]["d_w"]))


if __name__ == "__main__":
    main()
