"""Check the affine tilt in Lemma 8 by two-dimensional Fourier inversion.

Run with Python 3, NumPy and SciPy. For y = B beta + e, the target is
    sum_j exp(ell_j(beta)) phi_{V_j}(y - mu_j(beta)).
Each mu_j is affine, each log amplitude ell_j is quadratic. Its Fourier
representation uses z = theta_star + C (beta - beta_star) + i u, C = S^{-1} B.
The anchor theta_star is arbitrary. The benchmark differentiates the real
Gaussian kernels directly. Finite quadrature checks identities only.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.special import roots_legendre


def quadrature():
    x, w = roots_legendre(102)
    x *= 18.
    w *= 18. / (2. * np.pi)
    u = np.stack(np.meshgrid(x, x), axis=-1).reshape(-1, 2)
    return u, np.outer(w, w).ravel()


def instance(rng, skew):
    r = rng.uniform(-.25, .25)
    B = np.array([[1., r], [r, 1.]])
    S = rng.uniform(.9, 1.6) * B
    beta = rng.normal(0., .4, 2)
    e = rng.normal(0., .05, 2)
    theta = rng.normal(0., .5, 2)
    rows = []
    if skew:
        for _ in range(3):
            # delta = y - mu_j and G is its Jacobian with respect to beta.
            G = B - .11 * rng.normal(size=(2, 2))
            delta = G @ beta + e - rng.normal(0., .4, 2)
            V0 = .2 * rng.normal(size=(2, 2))
            V = .8 * S + V0.T @ V0
            L0 = .1 * rng.normal(size=(2, 2))
            L = L0 + L0.T
            q = rng.normal(0., .3, 2)
            amp = np.exp(q @ beta + .5 * beta @ L @ beta) / 3.
            rows.append((delta, G, V, amp, q + L @ beta, L))
    else:
        # For a scalar Gaussian error, the mixed shift is a*b / variance.
        t = rng.uniform()
        L = t * (B - np.eye(2)) / S[0, 0]
        amp = np.exp(.5 * beta @ L @ beta)
        rows.append((B @ beta + e, B, S, amp, L @ beta, L))
    return np.linalg.solve(S, B), theta, rows


def derivatives(C, theta, rows, grid):
    u, weights = grid
    z = theta + 1j * u  # At beta_star. The derivative of z is C.
    exact = np.zeros(7)
    fourier = np.zeros(7, complex)
    for delta, G, V, amp, grad, L in rows:
        # Density, gradient and Hessian on the original scale.
        iv = np.linalg.inv(V)
        f = amp * np.exp(-.5 * delta @ iv @ delta) / (2. * np.pi * np.sqrt(np.linalg.det(V)))
        h = grad - G.T @ iv @ delta
        H = L - G.T @ iv @ G
        exact += np.r_[f, f * h, (f * (H + np.outer(h, h))).ravel()]

        # Both -G.T @ C and -C.T @ G enter the second derivative.
        g = amp * weights * np.exp(.5 * np.sum((z @ V) * z, axis=1) - z @ delta)
        h = grad - z @ G + (z @ V - delta) @ C
        H = L - G.T @ C - C.T @ G + C.T @ V @ C
        # Bilinear product, without conjugation. Keep the imaginary error.
        fourier += np.r_[g.sum(), g @ h, (g.sum() * H + h.T @ (g[:, None] * h)).ravel()]
    return exact, fourier


def log_derivatives(values):
    h = values[1:3] / values[0]
    return h, values[3:].reshape(2, 2) / values[0] - np.outer(h, h)


def check(skew, seed):
    rng = np.random.default_rng(seed)
    grid = quadrature()
    worst = np.zeros(5)
    for _ in range(36):
        C, theta, rows = instance(rng, skew)
        true, calc = derivatives(C, theta, rows, grid)
        assert true[0] > 0. and calc[0].real > 0.
        err = abs(true - calc)
        g, H = log_derivatives(true)
        gh, Hh = log_derivatives(calc)
        if not skew:
            # Gaussian log curvature is constant, with the mixed term included.
            np.testing.assert_allclose(H, rows[0][-1] - rows[0][1].T @ C, atol=1e-13, rtol=0.)
        worst = np.maximum(worst, [err[0], err[1:3].max(), err[3:].max(),
                                   abs(g - gh).max(), abs(H - Hh).max()])
    assert np.isfinite(worst).all() and np.max(worst) < 1.e-10, worst
    print(('Skew mixture' if skew else 'Gaussian') + f', 36 cases, seed {seed}')
    for name, value in zip(('value', 'gradient', 'Hessian', 'log gradient', 'log Hessian'), worst):
        print(f'  {name:<12} {value:.3g}')


if __name__ == '__main__':
    print('Affine tilt, 102 x 102 Gauss-Legendre rule on [-18,18]^2')
    print('Largest absolute entrywise errors, including imaginary parts')
    check(False, 280125)
    check(True, 280124)
