"""Negative control for Section 10: the same random vertices with a frozen observer.

Put this file in checks/ and run it there (about 10 s). It reads data/new9000.csv
and writes nothing.

Vertices and probes use the seeds of replicate.py, so they coincide with sample E.
Only the edge cost changes: d^2 = dt^2 + dx^2 + d_eta^2, i.e. every u is (1,0) in
Q_u, while rapidity still costs d_eta^2. The causal rule, cutoff and kernel are
unchanged. The continuum fiber-to-fiber distance for this metric is exactly T.
Retention alpha is rescaled so that mean interior out-degree matches sample E.
Edge uniforms cannot be paired across the two geometries (different edge sets).
"""
import csv
import math

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree

from law_scores import T, F, TRAIN, POST, DEG, load
from replicate import pairs

N, K, DRAWS = 9000, 41, 32
R = .43 * (18000 / N * 8 / 7.388) ** (1 / 3)


def frozen(trial, target_degree):
    rng = np.random.default_rng([20261228, N, trial])
    t = np.r_[np.zeros(K), np.sort(rng.uniform(0, 5, N)),
              np.repeat([s * math.cosh(b) for s, b in pairs], K)]
    x = np.r_[np.zeros(K), rng.uniform(-2.6, 2.6, N),
              np.repeat([s * math.sinh(b) for s, b in pairs], K)]
    z = rng.uniform(-1.8, 1.8, len(t))
    end = N + 14 * K                         # sources, interior, 13 rest targets
    t, x, z = t[:end], x[:end], z[:end]
    ij = cKDTree(np.c_[t, x, z]).query_pairs(R, output_type='ndarray')
    a, b = ij[:, 0], ij[:, 1]
    later = t[a] > t[b]
    a, b = np.where(later, b, a), np.where(later, a, b)
    ok = (t[b] - t[a] > np.abs(x[b] - x[a])) & (a < N + K) & (b >= K)
    i, j = a[ok], b[ok]
    order = np.lexsort((j, i))
    i, j = i[order], j[order]
    d2 = (t[j] - t[i]) ** 2 + (x[j] - x[i]) ** 2 + (z[j] - z[i]) ** 2
    keep = np.exp(-d2 / R ** 2)
    interior = (i >= K) & (j >= K) & (j < N + K)
    full_degree = keep[interior].sum() / N   # expected out-degree at alpha = 1
    u = np.random.default_rng([20261228, 991, trial]).random(len(i))
    W, degree = [], []
    for target in target_degree:
        q = u < keep * min(1., target / full_degree)
        G = csr_matrix((np.sqrt(d2[q]), (i[q], j[q])), shape=(end, end))
        dist = dijkstra(G, directed=True, indices=np.arange(K), min_only=True)
        W.append(dist[N + K:].reshape(13, K).min(axis=1))
        degree.append(np.count_nonzero(q & interior) / N)
    return np.array(W), np.array(degree)


def main():
    weights, degrees = load('new9000')
    target = degrees.mean(axis=0)
    out = [frozen(g, target) for g in range(DRAWS)]
    ctrl = np.array([o[0] for o in out])
    ctrl_degree = np.array([o[1] for o in out]).mean(axis=0)
    assert np.isfinite(ctrl).all()
    boot = np.random.default_rng(1).integers(DRAWS, size=(10000, DRAWS))
    show = [6, 8, 10, 12]
    print('T                  ', np.round(T[show], 3))
    base = F / T
    print('fiber continuum W/T rel. T=2', np.round((base / base[5])[show], 3))
    for label, data, deg in [('fiber graph (E)', weights[:, :, :13], target),
                             ('frozen control', ctrl, ctrl_degree)]:
        for j, level in enumerate(DEG):
            y = data[:, j]
            mean = y.mean(axis=0)
            rel = (mean / T) / (mean[5] / T[5])
            bm = y[boot].mean(axis=1)
            ratio = (bm[:, 12] / 5) / (bm[:, 5] / 2)
            k = (y[:, TRAIN] * T[TRAIN]).sum() / (y[:, TRAIN] ** 2).sum()

            def score(ref):
                return 100 * np.mean(np.abs(k * mean[POST] - ref[POST]) / ref[POST])

            print(f'{label:16s} deg {level} (out {deg[j]:.3f}) W/T', np.round(rel[show], 3),
                  f' B(5)={rel[12]:.4f} [{np.quantile(ratio, .025):.4f}, {np.quantile(ratio, .975):.4f}]'
                  f'  fitted M_f={score(F):.2f} M_T={score(T):.2f}')


if __name__ == '__main__':
    main()
