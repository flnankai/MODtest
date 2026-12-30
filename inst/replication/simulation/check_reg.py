#!/usr/bin/env python3
"""Audit replication 0 of all 64 regression designs. Run next to regression.py.

Use the archived trials to validate MOD and CA-MOD. No new data are written. Only the Monte Carlo
decision is replayed using the simulation routine. Both observed statistics
and the target Gaussian correlation are computed independently.
"""
import csv
import gzip
from pathlib import Path
from unittest.mock import patch

import regression as reg
from check_ca import ERROR, compare, dense_check
from mod_size import gaussian_factor, np
from scipy.spatial.distance import pdist, squareform


def trials():
    archive = Path(__file__).resolve().parent / 'setting_ii_trials.csv.gz'
    with gzip.open(archive, 'rt') as f:
        for record in csv.DictReader(f):
            if int(record['rep']) == 0:
                yield [record[name] for name in reg.HEADER]


def reference(d, r, sizes):
    k, n, p, case = d
    rng = np.random.default_rng([261224052, *d, r])
    W = rng.normal(size=(n, 2))
    E = rng.normal(size=(n, p))
    last = sum(sizes[k//2:])
    mean, cov, df = (2., .8, 45) if k == 2 else (1.8, .75, 30)
    if case == 1:
        E[-last:] += mean / np.sqrt(p)
    elif case == 2:
        E[-last:] += np.sqrt(cov / np.sqrt(p)) * rng.normal(size=(last, 1))
    elif case == 3:
        E[-last:] *= np.sqrt((df-2) / rng.chisquare(df, size=(last, 1)))
    W0, E0 = reg.sample(d, r)
    compare('design', W0, W)
    compare('errors', E0, E)
    X = W @ np.ones((2, p)) + E
    for ix in np.split(np.arange(n), np.cumsum(sizes)[:-1]):
        Z = np.column_stack((np.ones(len(ix)),W[ix]))
        C = np.linalg.lstsq(Z,X[ix],rcond=None)[0]
        U = X[ix]-Z@C
        compare('normal equations', Z.T@U, 0.)
        H = Z@np.linalg.solve(Z.T@Z,Z.T)
        rW = np.linalg.inv(Z.T@Z)[0,0]
        X[ix] = C[0]+U*np.sqrt((1.-rW)/(1.-H.diagonal()))[:,None]
        a = np.linalg.pinv(Z)[0]
        F = a[None,:]+np.sqrt((1.-rW)/(1.-H.diagonal()))[:,None]*(np.eye(len(ix))-H)
        compare('intercept weights',a@a,rW)
        compare('location equivariance',F.sum(1),1.)
        compare('factor removal',F@W[ix],0.)
        compare('variance preservation',(F*F).sum(1),1.)
    compare('adjusted OLS vs QR', reg.residuals(W0,E0,sizes), X)
    shift = np.linspace(-3,4,p)
    compare('common shift',reg.residuals(W0,E0+shift,sizes),X+shift)
    group_shifts = np.repeat(np.arange(k),sizes)[:,None]*shift
    compare('different group shifts',reg.residuals(W0,E0+group_shifts,sizes),X+group_shifts)
    e = pdist(X)
    tau = np.sort(e)[(len(e)-1)//2]  # generalized inverse at 1/2
    A = squareform((e <= tau).astype(float))
    key = squareform(e**2).mean(axis=1)
    ties = np.random.default_rng([261224053, *d, r]).normal(size=n)
    return tau, A, key, ties


def check(row):
    k, n, p, case, r = map(int, row[:5])
    d = k, n, p, case
    sizes = [n//3, 2*n//3] if k == 2 else [n//6]*6
    compare('sample sizes', reg.group_sizes(k, n), sizes, 0.)
    tau, A, key, ties = reference(d, r, sizes)
    compare('archived median', float(row[5]), tau)
    with patch.object(reg, 'construct', wraps=reg.construct) as mod, \
         patch.object(reg, 'score', wraps=reg.score) as ca:
        replay = reg.one(d, r, sizes, np.tril_indices(n, -1))
    compare('MOD graph', mod.call_args.args[0].astype(float), A, 0.)
    compare('CA-MOD graph', ca.call_args.args[0], A, 0.)
    compare('ordering key', ca.call_args.args[2], key)
    compare('tie breaks', ca.call_args.args[3], ties, 0.)

    g = np.repeat(np.arange(k), sizes)
    m = np.asarray(sizes)[g]
    same = g[:, None] == g[None, :]
    between = (A * ~same).sum(1)/(n-m)
    within = (A * same).sum(1)/(m-1)
    C = A - (1-np.eye(n))*A.sum(1)[:, None]/(n-1)
    length = np.linalg.norm(C, axis=1)
    keep = length > 0
    v = (1+1/n)*length**2/(n-1)
    sd = np.sqrt(v*(1/(n-m)+1/(m-1)))
    t = np.max(((between[keep]-within[keep])/sd[keep])**2)
    compare('archived MOD', float(row[6]), t)
    compare('constant rows', int(row[7]), sum(~keep), 0.)
    B = C[keep] / length[keep, None]
    pi = np.asarray(sizes)/n
    U = (np.eye(k)-pi[:, None]) / np.sqrt(pi[:, None]*(1-pi[:, None]))
    U = (U*np.sqrt(pi))[g[keep]]
    Gamma = (U @ U.T) * (B @ B.T)
    _, b, active = reg.construct(A, sizes)
    F, lower = gaussian_factor(b, active, sizes)
    F = F[active] if k == 2 else np.tril(F) if lower else F
    compare('Gaussian correlation', F @ F.T, Gamma)
    if str(replay[9]) != row[9]:
        raise AssertionError(('simulation branch', d))
    cols = [8, 10, 11, 12]
    compare('MOD decision and simulation counts', [replay[j] for j in cols],
            [int(row[j]) for j in cols], 0.)

    stat, m0, finite, gumbel, _ = dense_check(A, sizes, key, ties)
    compare('archived CA-MOD', float(row[13]), stat, 5.e-4)
    compare('CA-MOD count and decisions', list(map(int, row[14:])),
            [m0, finite, gumbel], 0.)
    return d


if __name__ == '__main__':
    expected = {(k, n, p, c) for k, n in [(2, 150), (2, 300), (6, 600), (6, 900)]
                for p in (25, 50, 100, 200) for c in range(4)}
    found = [check(row) for row in trials()]
    if set(found) != expected or len(found) != 64 or set(reg.SETTINGS) != expected:
        raise AssertionError('Expected one trial for each of the 64 designs')
    print('Verified all 64 designs, one paired replication each.')
    for label, err in sorted(ERROR.items()):
        print(f'{label:42s}  {err:.3g}')
