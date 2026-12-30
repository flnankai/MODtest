"""Run python check_ca.py next to ca_mod.py. No output files are created.

Checks the published linear map by explicit dense matrices, and computes
finite-population variances by exhaustive assignments on small graphs.
If helmert.so is installed, both the C and NumPy branches are checked.
The optional CA_trials_v9.csv.gz is audited when located next to this file.
"""
import csv
import gzip
import math
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

import ca_mod as ca
from ca_mod import np
from scipy.linalg import helmert
from scipy.spatial.distance import pdist, squareform
from scipy.stats import norm

ALPHA = 0.05
ERROR = {}
TRIALS = {}


def compare(name, actual, target, tol=2.e-10):
    err = float(np.max(np.abs(np.asarray(actual) - np.asarray(target))))
    ERROR[name] = max(ERROR.get(name, 0.), err)
    if not err <= tol:
        raise AssertionError((name, err, tol))


@lru_cache(None)
def label_factor(sizes):
    """Sum over ordered labels of four *distinct* positions."""
    n = sum(sizes)
    total = 0.
    for labels in product(range(len(sizes)), repeat=4):
        counts = list(sizes)
        prob = 1.
        for i, k in enumerate(labels):
            prob *= counts[k] / (n - i)
            counts[k] -= 1
        def b(i, j):
            return n / sizes[labels[i]] if labels[i] == labels[j] else 0.
        total += prob * b(0, 1) * (b(0, 1) - 2 * b(0, 2) + b(2, 3))
    compare("four-label coefficient", ca.factor(np.array(sizes)), total)
    return total


def variance(A, sizes, h):
    """Off-diagonal least-squares projection and its Frobenius norm."""
    n = len(A)
    F = (h[None, :] + h[:, None]) * A / 2.
    a = np.linalg.solve((n-2)*np.eye(n) + np.ones((n, n)), F.sum(1))
    G = F - a[:, None] - a[None, :]
    np.fill_diagonal(G, 0.)
    lin = 2*a - h*A.sum(1)/(n-1)
    p = np.asarray(sizes)/n
    vl = np.dot(p, (1/p - len(p))**2) * n/(n-1)
    return 2*label_factor(tuple(sizes))*np.sum(G**2) + vl*np.dot(lin, lin), G


def assignments(sizes, positions):
    if len(sizes) == 1:
        yield (tuple(positions),)
    else:
        for group in combinations(sorted(positions), sizes[0]):
            for rest in assignments(sizes[1:], positions.difference(group)):
                yield (group,) + rest


def exhaustive(sizes):
    n = sum(sizes)
    rng = np.random.default_rng([137, *sizes])
    edges = pdist(rng.standard_normal((n, 4)))
    A = squareform((edges <= np.median(edges)).astype(float))
    d = A.sum(1)
    _, G = variance(A, sizes, np.ones(n))
    u = np.linalg.eigh(G)[1][:, -1]
    weights = np.array([np.ones(n), n*u**2-1, rng.standard_normal(n)])
    variances = np.array([variance(A, sizes, h)[0] for h in weights])
    values = []
    for groups in assignments(sizes, set(range(n))):
        val = np.zeros(len(weights))
        for group in groups:
            ix = list(group)
            within = A[np.ix_(ix, ix)].sum(1)
            val += weights[:, ix] @ (within - d[ix]*(len(ix)-1)/(n-1)) * n/len(ix)
        values.append(val)
    compare("enumerated mean", np.mean(values, axis=0), 0.)
    compare("enumerated variance", np.var(values, axis=0), variances)
    expected = math.factorial(n) // math.prod(math.factorial(k) for k in sizes)
    if len(values) != expected:
        raise AssertionError("Incorrect number of assignments")
    return len(values)


def dense_check(A, sizes, key, ties):
    n, K = len(A), len(sizes)
    N = n-1
    g = np.repeat(range(K), sizes)
    m = np.asarray(sizes)[g]
    p, f = m/n, (m-1)/N
    d = A.sum(1)
    same = (g[:, None] == g[None, :]).astype(float)
    w = (A*same).sum(1)
    q = d/N
    v = (1+1/n)*q*(1-q)
    delta = (d-w)/(n-m) - w/(m-1)
    den = np.sqrt(v*(1/(n-m) + 1/(m-1)))
    T = np.divide(delta, den, out=np.zeros(n), where=den > 0)
    c = np.sqrt(p*(1-p)/((1+1/n)*f*(1-f)))
    P = np.eye(n) - same/m[:, None]
    B = A - q[:, None]*(1-np.eye(n))
    lengths = np.linalg.norm(B, axis=1)
    B[lengths > 0] /= lengths[lengths > 0, None]
    Bc = (np.eye(n) - np.ones((n, n))/n) @ B
    ordered = sorted(range(n), key=lambda i: (d[i], key[i], ties[i]))
    b = math.ceil(K*math.log(n))
    H = np.zeros((n, n))
    order, starts, counts = [], [], []
    for low in range(0, n, b):
        for k in range(K):
            cell = [i for i in ordered[low:low+b] if g[i] == k]
            if cell:
                t, r = len(order), len(cell)
                mat = helmert(r, full=True)
                mat[1:] *= -1
                H[t:t+r, cell] = mat
                starts.append(t)
                counts.append(r)
                order.extend(cell)
    compare("Helmert orthogonality", H.T @ H, np.eye(n))
    geom = np.linalg.norm(H @ Bc, axis=1)
    scale = np.maximum(geom, np.abs(H).sum(1)/(2*np.sqrt(np.log(n))))
    W = (H @ P)/scale[:, None]/c[None, :]

    def replace(i, h):
        var, G = variance(A, sizes, h)
        W[starts[i]] = -h*np.sqrt(N*f*(1-f)*v)/(p*np.sqrt(var)) if var > 1.e-14 else 0.
        return G

    G = replace(0, np.ones(n))
    eigen, V = np.linalg.eigh(G)
    replace(1, n*V[:, -1]**2-1.)
    reference = W @ T
    contrasts = n - len(starts)
    crit = norm.ppf((1+(1-ALPHA)**(1/contrasts))/2)**2
    gum = 2*np.log(n)-np.log(np.log(n))-np.log(np.pi)-2*np.log(-np.log(1-ALPHA))
    for use_c in ([False, True] if ca.fast is not None else [False]):
        M, cv, gc, o, a, sz, B0, u = ca.score(A, sizes, key, ties, use_c=use_c, detail=True)
        compare("cell indices", o, order, 0)
        compare("cell starts", a, starts, 0)
        compare("cell lengths", sz, counts, 0)
        compare("normalized rows", B0, B)
        j = np.concatenate([np.arange(r) for r in counts])
        lengths0 = ca.norms(B0, o, a, sz, j, use_c)
        compare("centered norms " + ("C" if use_c else "NumPy"), lengths0, geom)
        compare("finite cutoff", cv, crit)
        compare("Gumbel cutoff", gc, gum)
        compare("top eigenpair relative residual",
                np.linalg.norm(G @ u - eigen[-1]*u)/max(1, abs(eigen[-1])), 0., 2.e-6)
        compare("dense map with full eigensolve", M, reference, 1.e-4)
        replace(1, n*u**2-1.)
        compare("dense map with shared eigenvector", M, W @ T)
    stat = np.max(reference**2)
    actual, m0, s, z, nzero = ca.score(A, sizes, key, ties)
    compare("maximum square", actual, stat, 5.e-4)
    compare("decisions and counts", [m0, s, z, nzero],
            [contrasts, int(stat > crit), int(stat > gum), np.count_nonzero(v == 0)], 0)
    return stat, m0, s, z, nzero


def sampled_checks():
    designs = [(2,150,50,0,0), (2,300,2,0,0), (6,300,200,0,0), (6,600,500,0,0),
               ca.TABLE[0], ca.TABLE[4], ca.TABLE[26], ca.MIX[1], ca.CURVE[-1]]
    for des in designs:
        K, n, p, case, code = des
        sizes = [n//3, 2*n//3] if K == 2 else [n//K]*K
        rng = np.random.default_rng([26122410,K,n,p])
        for r in range(2):
            X = ca.generate(des, r) if case else rng.standard_normal((n, p))
            D = squareform(pdist(X, 'sqeuclidean'))
            sorted_edges = np.sort(D[np.triu_indices(n, 1)])
            for _, j, A, key, ties in ca.samples(des, r, r+1):
                q = ca.GRIDS[j]
                cutoff = sorted_edges[math.ceil(q*len(sorted_edges))-1]
                expected = (D <= cutoff).astype(float)
                np.fill_diagonal(expected, 0.)
                compare("empirical graph", A, expected, 0.)
                compare("secondary sorting key", key, D.mean(1))
                trial = (K, n, p, case, code/1000, q, r)
                TRIALS[trial] = dense_check(expected, sizes, D.mean(1), ties)
    # Three unequal groups, including a center with no neighbors.
    rng = np.random.default_rng(246810)
    X = rng.standard_normal((120, 9))
    X[0] += 100
    D = squareform(pdist(X, 'sqeuclidean'))
    A = (D <= np.median(D[np.triu_indices(120, 1)])).astype(float)
    np.fill_diagonal(A, 0.)
    dense_check(A, [21, 39, 60], D.mean(1), rng.standard_normal(120))


def archived_checks():
    path = Path(__file__).with_name("CA_trials_v9.csv.gz")
    if not path.is_file():
        return
    found = set()
    with gzip.open(path, "rt") as stream:
        rows = csv.reader(stream)
        next(rows)
        for row in rows:
            key = tuple(map(float, row[:7]))
            if key in TRIALS:
                compare("archived maximum square", float(row[7]), TRIALS[key][0], 5.e-4)
                compare("archived decisions and counts", list(map(int, row[8:])), TRIALS[key][1:], 0.)
                if key in found:
                    raise AssertionError("Duplicate archived trial")
                found.add(key)
    if found != set(TRIALS):
        raise AssertionError("Missing archived trials")
    print(f"Verified {len(found)} archived trials")


if __name__ == "__main__":
    for sizes in ((3,6), (2,3,4), (2,2,2)):
        print(f"Verified {exhaustive(sizes)} assignments for group sizes {sizes}")
    sampled_checks()
    print(f"Verified {len(TRIALS)} simulated graphs and one unequal three-group graph")
    archived_checks()
    for label, err in sorted(ERROR.items()):
        print(f"{label:42s}  {err:.3g}")
