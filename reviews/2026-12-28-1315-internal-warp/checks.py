"""Numerical checks of the statements in note.md, on synthetic data.   python checks.py"""
import numpy as np

rng = np.random.default_rng(5)
N = 60                                                    # atoms
x0 = np.cumsum(rng.normal(size=(N, 3)) * 2.2, 0)
x0 -= x0.mean(0)
x0 *= 9 / np.sqrt((x0 ** 2).sum(1).mean())                # radius of gyration 9 A
f = rng.choice([6., 7., 8.], N)
OPS = [(np.diag(r).astype(float), np.array(t)) for r, t in (((1, 1, 1), (0, 0, 0)), ((-1, -1, 1), (.5, 0, .5)),
                                                            ((-1, 1, -1), (0, .5, .5)), ((1, -1, -1), (.5, .5, 0)))]


def rot(w):
    a = np.linalg.norm(w)
    if a == 0: return np.eye(3)
    k = w / a
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(a) * K + (1 - np.cos(a)) * K @ K


def F_direct(H, O, Q, t, x):
    """atoms placed in the crystal, summed over the unit cell"""
    fr = (x @ Q.T + t) @ np.linalg.inv(O).T
    return sum((f * np.exp(2j * np.pi * (H @ (R @ fr.T + tr[:, None])))).sum(1) for R, tr in OPS)


def F_internal(H, O, Q, t, x, deriv=False):
    """transform of the molecule in its own frame, sampled at s = Q^T O^-T R^T h"""
    F, J = 0, 0
    for R, tr in OPS:
        hr = H @ R
        s = hr @ np.linalg.inv(O) @ Q
        ph = np.exp(2j * np.pi * (H @ tr + hr @ np.linalg.inv(O) @ t))
        e = f * np.exp(2j * np.pi * s @ x.T) * ph[:, None]
        F = F + e.sum(1)
        if deriv: J = J + 2j * np.pi * e[:, :, None] * s[:, None, :]
    return (F, J.reshape(len(H), -1)) if deriv else F


# 1. internal-frame form
O0 = np.diag([42., 52., 89.])
On = np.diag([42.4, 51.8, 89.5])
H = np.array([(h, k, l) for h in range(9) for k in range(11) for l in range(18) if (h, k, l) != (0, 0, 0)], float)
H = H[np.linalg.norm(H @ np.linalg.inv(O0), axis=1) < 1 / 5.0]
Q, t = rot(np.array([.3, -.2, .5])), np.array([9., 14., 21.])
u = rng.normal(size=(N, 3)) * .05
a, b = F_direct(H, On, Q, t, x0 + u), F_internal(H, On, Q, t, x0 + u)
print("1 internal-frame form, largest relative error %.1e" % (abs(a - b).max() / abs(a).max()))

# 2. orthogonal basis over the atoms: rigid (6), stretch (6), and the kernel eigenvectors of the first version of the note; metric M
m = f / f.mean()
M = np.repeat(m, 3)
rigid = [np.tile(e, (N, 1)) for e in np.eye(3)] + [np.cross(e, x0) for e in np.eye(3)]
stretch = []
for i, j in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)):
    E = np.zeros((3, 3)); E[i, j] = E[j, i] = 1
    stretch.append(x0 @ E)
A = np.array([g.ravel() for g in rigid + stretch]).T
r = np.sqrt(M)[:, None]
Qa = np.linalg.qr(r * A)[0]                               # Gram-Schmidt in the metric: rigid first, then stretch
S = np.exp(-((x0[:, None] - x0[None]) ** 2).sum(-1) / 2 / 7 ** 2)
P = np.eye(3 * N) - Qa @ Qa.T
lam, V = np.linalg.eigh(P @ (r * np.kron(S, np.eye(3)) * r.T) @ P)
lam, V = lam[::-1], V[:, ::-1]
psi, sigma_basis = V[:, :20] / r, Qa / r
B = np.c_[sigma_basis, psi]
print("2 basis: largest departure of B'MB from identity %.1e; eigenvalues 1, 5, 20: %s" % (abs(B.T @ (M[:, None] * B) - np.eye(B.shape[1])).max(), lam[[0, 4, 19]].round(2)))

# 3. a rigid molecule in a changed cell: stretch found with the crystal's own cell, and with one common cell
Fo = F_internal(H, On, Q, t, x0)
st = sigma_basis[:, 6:]


def solve(O):
    F, J = F_internal(H, O, Q, t, x0, True)
    X = J @ sigma_basis
    y = Fo - F
    c = np.linalg.lstsq(np.r_[X.real, X.imag], np.r_[y.real, y.imag], rcond=None)[0]
    return np.sqrt(((st @ c[6:]) ** 2).sum() / N)


print("3 rigid molecule, cell changed: rms stretch with own cell %.1e A, with one common cell %.3f A" % (solve(On), solve(O0)))

# 4. integrated likelihood: Woodbury/Laplace form against the dense Gaussian, nuisance columns integrated with a flat prior
p, q, k = 200, 12, 5
J, R = rng.normal(size=(p, q)), rng.normal(size=(p, k))
w = rng.uniform(.3, 3, p)
G = rng.normal(size=(q, q)); Sig = G @ G.T / q + .05 * np.eye(q)
y = R @ rng.normal(size=k) + J @ np.linalg.cholesky(Sig) @ rng.normal(size=q) + rng.normal(size=p) / np.sqrt(w)
W = np.diag(w); Pn = W - W @ R @ np.linalg.solve(R.T @ W @ R, R.T @ W)
Hn, g = J.T @ Pn @ J, J.T @ Pn @ y
c = np.linalg.solve(Hn + np.linalg.inv(Sig), g)
ld = lambda X: np.linalg.slogdet(X)[1]
short = -.5 * ((y - J @ c) @ Pn @ (y - J @ c) + c @ np.linalg.solve(Sig, c)) - .5 * ld(np.eye(q) + Sig @ Hn) + .5 * np.log(w).sum() - .5 * ld(R.T @ W @ R)
C = np.diag(1 / w) + J @ Sig @ J.T; Ci = np.linalg.inv(C)
Pc = Ci - Ci @ R @ np.linalg.solve(R.T @ Ci @ R, R.T @ Ci)
dense = -.5 * y @ Pc @ y - .5 * ld(C) - .5 * ld(R.T @ Ci @ R)
print("4 integrated likelihood, short form %.6f, dense form %.6f" % (short, dense))

# 5. prior covariance from best values alone, and with their uncertainty (EM); weak data
q, n = 6, 4000
true = np.diag([1., .6, .3, .1, .05, .02])
Hs = np.diag([.3, 3., .3, 3., .3, 3.])
cn = rng.normal(size=(n, q)) * np.sqrt(np.diag(true))
gn = cn @ Hs + rng.normal(size=(n, q)) * np.sqrt(np.diag(Hs))
ch = gn @ np.linalg.inv(Hs + np.eye(q))
print("5 variances one pass, fixed unit prior, best values", np.diag(ch.T @ ch / n).round(3), "true", np.diag(true))
for lab, unc in (("best values alone, iterated", 0), ("with uncertainty", 1)):
    Sg = np.eye(q)
    for _ in range(3000):
        Vn = np.linalg.inv(Hs + np.linalg.inv(Sg + 1e-12 * np.eye(q)))
        ch = gn @ Vn
        Sg = ch.T @ ch / n + unc * Vn
    print("5 variances", lab, np.diag(Sg).round(3), "true", np.diag(true))

# 6. share of the information that comes from the data
L_ = np.linalg.cholesky(Sig); gam = np.linalg.eigvalsh(L_.T @ Hn @ L_)
print("6 sum of shares %.6f, trace form %.6f" % ((gam / (1 + gam)).sum(), np.trace(np.linalg.solve(Hn + np.linalg.inv(Sig), Hn))))

# 7. warp from Sobol control points: orthogonality, and what a new draw of the points changes
from scipy.stats import qmc  # noqa: E402

rng = np.random.default_rng(11)
Na, rad, rc = 700, 17.3, 7.0                              # a ball with the volume of an 18 kDa protein
xa = rng.normal(size=(Na, 3)); xa *= (rad * rng.random(Na) ** (1 / 3) / np.linalg.norm(xa, axis=1))[:, None]
xa -= xa.mean(0)
kern = lambda a, b: np.exp(-((a[:, None] - b[None]) ** 2).sum(-1) / 2 / rc ** 2)
aff = np.array([np.tile(e, (Na, 1)).ravel() for e in np.eye(3)] + [(xa[:, [j]] * np.eye(3)[i]).ravel() for i in range(3) for j in range(3)]).T
Qf = np.linalg.qr(aff)[0]                                 # all 12 rigid and stretch fields


def points(P, seed):
    s = qmc.Sobol(3, seed=seed).random_base2(13) * 2 * rad - rad
    d = np.sqrt(((s[:, None] - xa[None]) ** 2).sum(-1)).min(1)
    return s[d < 3.0][:P]                                 # inside the mask: within 3 A of an atom


def columns(P, seed):
    g = points(P, seed)
    X = np.kron(kern(xa, g) @ np.linalg.inv(np.linalg.cholesky(kern(g, g) + 1e-6 * np.eye(P))).T, np.eye(3))
    return X - Qf @ (Qf.T @ X)                            # unit-variance coefficients


truth = (np.linalg.cholesky(kern(xa, xa) + 1e-6 * np.eye(Na)) @ rng.normal(size=(Na, 3))).ravel()
truth -= Qf @ (Qf.T @ truth)
truth /= np.sqrt((truth ** 2).sum() / Na)                  # 1 unit rms per atom
for nobs in (60, 1000):                                    # few and many observations of the field through random linear views
    Jx = rng.normal(size=(nobs, 3 * Na)) / np.sqrt(3 * Na)
    noise = .3 * np.std(Jx @ truth)
    yy = Jx @ truth + noise * rng.normal(size=nobs)
    for P in (15, 30, 60, 120):
        fl, sd = [], []
        for seed in range(8):
            X = columns(P, seed) / np.sqrt(3)
            Z = Jx @ X
            C_ = np.linalg.inv(Z.T @ Z / noise ** 2 + np.eye(3 * P))
            fl.append(X @ (C_ @ (Z.T @ yy)) / noise ** 2)
            sd.append(np.sqrt(np.einsum("ij,jk,ik->", X, C_, X) / Na))
        fl = np.array(fl)
        print("7 observations %4d points %3d: spread over 8 draws %.3f, posterior spread in one draw %.3f, error against truth %.3f (field = 1)" % (
            nobs, P, np.sqrt(((fl - fl.mean(0)) ** 2).sum() / 7 / Na), np.mean(sd), np.sqrt(((fl - truth) ** 2).sum(1).mean() / Na)))
print("7 largest overlap of a control-point field with rigid motion or stretch %.1e" % abs(Qf.T @ X).max())
