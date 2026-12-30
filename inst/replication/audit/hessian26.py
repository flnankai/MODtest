"""Finite tests of two curvature identities in Lemma 8.

Run with Python 3, NumPy and SciPy. Quadrature uses a centered, skewed normal
mixture and a fixed real tilt. These checks concern the integration-by-parts
and bilinear covariance identities only. They do not assess asymptotic rates.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.hermite_e import hermegauss
from scipy.special import logsumexp


def disk(radius=4.0):
    """Integrate separately on the inner disk and the outer annulus."""
    r, w = leggauss(20)
    r = np.r_[radius * (1 + r) / 4, radius * (3 + r) / 4]
    w = np.tile(w, 2)
    theta = np.arange(48) * 2 * np.pi / 48
    unit = np.column_stack((np.cos(theta), np.sin(theta)))
    u = (r[:, None, None] * unit).reshape(-1, 2)
    weight = np.repeat(radius / 4 * r * w * 2 * np.pi / 48, 48)

    # A C^3 radial cutoff equals one up to radius R/2 and vanishes at R.
    norm = np.linalg.norm(u, axis=1)
    s = np.maximum(2 * norm / radius - 1, 0)
    chi = 1 - s**4 * (35 - 84 * s + 70 * s**2 - 20 * s**3)
    grad = (-280 / radius * s**3 * (1 - s)**3 / norm)[:, None] * u
    assert np.all((0 <= chi) & (chi <= 1))
    assert np.all(chi[norm <= radius / 2] == 1)
    return u, weight, chi, grad


def logdensity(v):
    """Log density up to an additive constant and its first derivative."""
    terms = np.stack((np.log(.75) - (v + .2)**2 / 2,
                      np.log(.25) - (v - .6)**2 / 2))
    ell = logsumexp(terms, axis=0)
    return ell, -(v + .2) + .8 * np.exp(terms[1] - ell)


def check(m, t, rng, grid):
    # Each of the two columns is a leverage-adjusted design with d = p = 1.
    while True:
        T = rng.normal(size=(m, 2))
        T /= np.linalg.norm(T, axis=0)
        T *= np.sqrt(1 - T**2)
        T /= np.linalg.norm(T, axis=0)
        if abs(T[:, 0] @ T[:, 1]) < .35:
            break
    B = T.T @ T
    S = 1.12 * B
    beta = .45 * rng.normal(size=2)
    e = .03 * rng.normal(size=2)
    y = B @ beta + e
    u, weight, chi, grad = grid
    z = np.linalg.solve(S, y) + 1j * u

    # The row law is .75 N(-.2,1) + .25 N(.6,1), of variance 1.12.
    x, w = hermegauss(26)
    x = np.r_[x - .2, x + .6]
    w = np.r_[w * .75, w * .25] / np.sqrt(2 * np.pi)
    a1, a2 = T[:, 0, None] * beta[0], T[:, 1, None] * beta[1]
    l1, s1 = logdensity(x - a1)
    l2, s2 = logdensity(x - a2)
    ell, score = logdensity(x - a1 - a2)
    d = l1 + l2 - ell - logdensity(x)[0]
    db = t * np.stack(((score - s1) * T[:, 0, None],
                       (score - s2) * T[:, 1, None]), axis=-1)
    W = w * np.exp((z @ T.T)[:, :, None] * x + t * d)
    factors = W.sum(axis=-1)
    assert np.min(abs(factors)) > 1e-8
    W /= factors[:, :, None]
    J = weight * np.exp(np.log(factors).sum(axis=1) - z @ y)
    assert J.sum().real > 0 and abs(J.sum().imag) < 1e-10
    J /= J.sum()

    # The complex covariance uses transpose without conjugation.
    EX = W @ x
    L = EX @ T - y
    h = np.einsum("ijk,jkl->il", W, db) - z @ B
    Kbz = np.einsum("ijk,jkl,jp->ilp", W * (x - EX[:, :, None]), db, T)
    centered = h - J @ h
    boundary = centered.T @ (J[:, None] * grad)
    interior = 1j * (np.einsum("i,ijk->jk", J * chi, Kbz - B)
                     + centered.T @ ((J * chi)[:, None] * L))
    # The integral of the entire derivative, including the cutoff, is zero.
    residual = boundary + interior
    a = h + L @ np.linalg.inv(S) @ B
    decomposition = (centered.T @ (J[:, None] * a)
                     - centered.T @ (J[:, None] * L) @ np.linalg.inv(S) @ B
                     - centered.T @ (J[:, None] * h))
    return abs(residual).max(), abs(decomposition).max(), abs(boundary).max()


if __name__ == "__main__":
    rng = np.random.default_rng(2026122926)
    grid = disk()
    cases = [check(m, t, rng, grid) for m in (12, 22, 37)
             for t in (0., .5, 1.) for _ in range(2)]
    ibp, cov, boundary = np.max(cases, axis=0)
    assert len(cases) == 18 and ibp < 1e-10 and cov < 1e-10
    assert boundary > 1e-4
    print("Skew normal mixture, 18 cases, m = 12, 22, 37 and t = 0, 1/2, 1")
    print("Maximum absolute integration-by-parts residual %.4g" % ibp)
    print("Maximum absolute bilinear covariance residual %.4g" % cov)
    print("Largest absolute cutoff derivative term %.4g" % boundary)
