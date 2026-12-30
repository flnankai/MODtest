"""Finite checks of the Fisher information and determinant terms in Lemma 7.
Run with python3 -B cancel26.py and NumPy + SciPy. These calculations test
algebraic identities, not the asymptotic bound on the remainder.
"""
import numpy as np
from scipy.special import expit, roots_legendre

# Three centered laws, with common component variance within each mixture.
laws = [([1.], [0.], 1.), ([.75, .25], [-.4, 1.2], .85),
        ([.2, .8], [-1.6, .4], 1.1)]


def integrate(law, radius, width, order):
    """On the transition interval use psi = expit(1/u - 1/(1-u)).
    The plateau and the zero extension join with all derivatives zero.
    """
    weights, locations, sd = map(np.asarray, law)
    t, w = roots_legendre(order)
    u = (t+1)/2
    z = 1/u-1/(1-u)
    dz = -1/u**2-1/(1-u)**2
    ddz = 2/u**3-2/(1-u)**3
    taper = expit(z)
    g1 = expit(-z)*dz/width
    g2 = expit(-z)*(ddz-taper*dz**2)/width**2
    outer = radius+width*u
    x = np.r_[radius*t, -outer, outer]
    weight = np.r_[radius*w, width*w/2, width*w/2]
    psi = np.r_[np.ones_like(t), taper, taper]
    logpsi1 = np.r_[np.zeros_like(t), -g1, g1]
    logpsi2 = np.r_[np.zeros_like(t), g2, g2]

    score = (locations-x[:, None])/sd**2
    components = weights*np.exp(-.5*(sd*score)**2)/(sd*np.sqrt(2*np.pi))
    f = components.sum(axis=1)
    s = (components*score).sum(axis=1)/f
    h = (components*(score-s[:, None])**2).sum(axis=1)/f-1/sd**2
    mass = weight*f*psi**8
    mass /= mass.sum()
    s0 = s+8*logpsi1
    xc = x-mass@x
    var = mass@(xc**2)
    J = mass@(s0**2)
    # E grad^2 log f, cutoff term and Fisher excess before weighting.
    return np.array([var, J, mass@h, 8*(mass@logpsi2), mass@(xc*s0),
                     mass@((s0+xc/var)**2)])


cases = [(law, r, w) for law in laws for r in (1., 2., 3., 4., 5.)
         for w in (.75, 1.25)]
def run(k):
    return np.array([integrate(*case, k) for case in cases])

rows = run(256)
err_q = np.max(np.abs(rows-run(160)))
var, J, H, cutoff, cross, excess = rows.T
err_s = np.max(np.abs(cross+1))
err_j = np.max(np.abs(var*(J-excess)-1))
err_t = np.max(np.abs(var*(H+J+cutoff)))
assert max(err_q, err_s, err_j, err_t) < 2.e-10
assert np.min(var*J) >= 1-2.e-12
print(f"{len(rows)} cutoff laws (Gaussian and two skew mixtures), "
      f"max 160 vs 256 node error {err_q:.3g}")
print(f"Score identity error {err_s:.3g}, Fisher excess error {err_j:.3g}, "
      f"weighted Hessian identity error {err_t:.3g}")

# Rotate independent coordinates and apply an invertible linear scaling.
rng = np.random.default_rng(2026122926)
def ortho(n):
    return np.linalg.qr(rng.normal(size=(n, n)))[0]


def trace_cases():
    for p in (1, 3, 9, 31):
        A = ortho(p)*np.linspace(.75, 1.25, p)
        inv = np.linalg.inv(A)
        for j in range(len(rows)):
            s2, info, base, boundary = rows[(j+np.arange(p)) % len(rows), :4].T
            S = (A*s2)@A.T
            def weighted(v):
                return np.trace(S@((inv.T*v)@inv))
            T, I, C = map(weighted, (base, info, boundary))
            assert abs(T+I+C) < 2.e-10 and I >= p-2.e-10
            yield p, T, I, C


def spectra():
    # Evaluate the difference by integration to avoid near-zero cancellation.
    t, w = roots_legendre(48)
    t, w = (t+1)/2, w/2
    grid = np.array([0., 1.e-12, 1.e-8, 1.e-5, .001, .1, .27, .49])
    for d in (1, 3, 7):
        A, B = ortho(d), ortho(d)
        tests = [np.full(d, s) for s in grid]
        if d > 1:
            tests.append(grid[np.linspace(0, len(grid)-1, d).astype(int)])
        for sigma in tests:
            R = (A*sigma)@B.T
            Gram = np.block([[np.eye(d), R], [R.T, np.eye(d)]])
            sign, logdet = np.linalg.slogdet(Gram)
            assert sign > 0
            X = R.T@R
            overlap = np.trace(np.linalg.solve(np.eye(d)-X, X))
            u = sigma**2
            remainder = -u**2*((t/(1-u[:, None]*t)**2)@w)
            assert np.all(remainder[u > 0] < 0) and np.all(remainder[u == 0] == 0)
            assert np.all(remainder <= -(0.5-1.e-13)*u**2)
            assert abs(logdet-np.log1p(-u).sum()) < 1.e-12
            assert abs(overlap-(u/(1-u)).sum()) < 1.e-12
            yield logdet, overlap, remainder.sum()


pairs = list(spectra())
traces = list(trace_cases())
errors = []
for p, T, I, C in traces:
    for logdet, overlap, remainder in pairs:
        lhs = -p*logdet+T*overlap
        rhs = p*remainder-(I-p)*overlap-C*overlap
        errors.append(abs(lhs-rhs))
        assert lhs <= abs(C)*overlap+2.e-10
assert max(errors) < 2.e-10
print(f"{len(traces)} weighted traces, {len(pairs)} spectra including zero "
      f"and 1e-12, {len(errors)} determinant checks")
print(f"All scalar remainders nonpositive, max cancellation error {max(errors):.3g}")
