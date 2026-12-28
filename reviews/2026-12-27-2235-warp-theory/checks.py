"""Numerical checks of the statements in the appendix on displacement and local shape change. Synthetic data only; run: python checks.py"""
import numpy as np
from numpy.linalg import solve, inv, svd, eigh, qr
rng = np.random.default_rng(20261227)
out = lambda n, *a: print(n, *a)

# C1  push-forward structure factor: first-order term, and quadratic decay of the error
M, H = 60, 400
x = rng.uniform(0, 20, (M, 3)); f = rng.uniform(5, 8, M); s = rng.normal(size=(H, 3)); s *= (rng.uniform(.05, .5, H) / np.linalg.norm(s, axis=1))[:, None]
A = rng.normal(size=(3, 3)) * .05; field = lambda r: np.sin(r @ A.T)                      # a smooth displacement field
F = lambda u: np.exp(2j*np.pi*s @ (x+u).T) @ f
d1 = (2j*np.pi*(s @ field(x).T) * np.exp(2j*np.pi*s @ x.T)) @ f
e = [np.linalg.norm(F(t*field(x)) - F(0*x) - t*d1) / np.linalg.norm(t*d1) for t in (.1, .05, .025)]
out("C1 relative error of the first-order term at scale 0.1, 0.05, 0.025:", np.round(e, 4), "ratios", np.round([e[0]/e[1], e[1]/e[2]], 2))

# C2  a molecule that follows the lattice, and a wrong cell, give the same fitted strain
O = np.diag([43., 52.5, 89.2]); O1 = np.diag([43.1, 52.4, 89.4]); frac = rng.random((30, 3)); X0 = frac @ O.T
E_follow = (O1 @ inv(O)) - np.eye(3)                                                         # true coordinates scale with the cell
true_frac = X0 @ inv(O).T; assigned = true_frac @ O1.T                                        # true cell O, recorded cell O1
E_wrong = np.linalg.lstsq(X0, assigned - X0, rcond=None)[0].T
out("C2 largest difference between the two strains:", f"{abs(E_follow - E_wrong).max():.1e}", "strain diagonal", np.round(np.diag(E_follow), 5))

# C3  eliminating the nuisance block equals the joint penalised fit
P, q, p = 500, 25, 12; N_ = rng.normal(size=(P, q)); S = rng.normal(size=(P, p)) + N_[:, :p]*.7; w = rng.uniform(.3, 3, P); y = rng.normal(size=P)
W = np.diag(w); K = np.c_[N_, S]; joint = solve(K.T@W@K + np.diag(np.r_[np.zeros(q), np.ones(p)]), K.T@W@y)[q:]
R = lambda B: S.T@W@B - S.T@W@N_@solve(N_.T@W@N_, N_.T@W@B); b = solve(R(S)+np.eye(p), R(y))
out("C3 largest difference, elimination against joint fit:", f"{abs(joint-b).max():.1e}")

# C4  a displacement that lies in the frame of the window leaves the shape estimate unchanged
b2 = solve(R(S)+np.eye(p), R(y + N_@rng.normal(size=q)*5)); out("C4 change of the shape estimate after a frame displacement:", f"{abs(b2-b).max():.1e}")

# C5  covariance across halves: mean zero under noise; the same-half version is biased upward
n = 6; J = np.eye(n) - 1/n; G = S.T@W@S/2; L = np.linalg.cholesky(inv(G)); Hs = solve(G+np.eye(p), G)
def tr(sig):
    a, c = (sig + rng.normal(size=(n, p))@L.T)@Hs.T, (sig + rng.normal(size=(n, p))@L.T)@Hs.T
    f_ = lambda u, v: np.trace(J@(u@G@v.T + v@G@u.T)@J)/2
    return f_(a, c), f_(a, a)
z = np.array([tr(0) for _ in range(20000)]); sig = rng.normal(size=(n, p))*.05; z1 = np.array([tr(sig)[0] for _ in range(20000)]); t = sig@Hs.T; truth = np.trace(J@t@G@t.T@J)
out("C5 no change: across halves %.4f +/- %.4f, within a half %.3f" % (z[:, 0].mean(), z[:, 0].std()/141.4, z[:, 1].mean()), "| with change: %.4f +/- %.4f, expected %.4f" % (z1.mean(), z1.std()/141.4, truth))

# C6  sign and rotation of a window's components drop out of a_n t_w and of the covariance between crystals
B = rng.normal(size=(n, p)); Mw = J@B@G@B.T@J; l, V = eigh(Mw); a = V[:, -3:]; Tw = a.T@J@B; Q = qr(rng.normal(size=(3, 3)))[0]
out("C6 change of a_n t_w under a rotation:", f"{abs(a@Tw - (a@Q)@(Q.T@Tw)).max():.1e}")

# C7  the mean must leave out the crystal being predicted
def leak(k=2, d=60, reps=3000, inc=True):
    r = []
    for _ in range(reps):
        D = rng.normal(size=(6, d)); o = D[:5]; h = D[5]; mu = D.mean(0) if inc else o.mean(0); Vt = svd((o-mu), full_matrices=False)[2][:k]; r.append(((h-mu)@Vt.T)@(Vt@(h-mu))/((h-mu)@(h-mu)))
    return np.mean(r)
out("C7 share of an unrelated sixth crystal captured by two modes of the other five: mean over six %.3f, mean over five %.3f, chance %.3f" % (leak(), leak(inc=False), 2/60))

# C8  phases of the ground state carry half of an acentric change
c = np.exp(2j*np.pi*rng.random(200000)); dF = rng.normal(size=200000) + 1j*rng.normal(size=200000); ip = (dF*np.conj(c)).real*c
out("C8 height recovered from the in-phase part of an acentric change: %.3f" % ((ip*np.conj(dF)).real.sum()/(abs(dF)**2).sum()))

# C9  a displacement mode and a density component along its tangent are one and the same to first order
Jm = np.array([(2j*np.pi*(s @ (np.eye(3)[i]*field(x)[:, [i]]).T)*np.exp(2j*np.pi*s@x.T))@f for i in range(3)]).T; t0 = d1.copy(); r = t0 - Jm@np.linalg.lstsq(Jm, t0, rcond=None)[0]
out("C9 part of the tangent component left after projection:", f"{np.linalg.norm(r)/np.linalg.norm(t0):.1e}")
