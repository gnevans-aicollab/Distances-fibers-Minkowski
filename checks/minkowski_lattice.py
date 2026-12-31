#!/usr/bin/env python3
"""Test a random directed lattice on Minkowski spacetime times H^n (c=1).

Python 3.10+ and numpy, scipy, matplotlib. Run without arguments for a
one-minute experiment. Use --help or --self-test for more options.

The simulation and the unrestricted continuum benchmark are independent.
Coordinates are used to generate edges. Hop distances subsequently use only
adjacency. Weighted distances are a separate diagnostic on the same graph.

The random interior is a homogeneous Poisson sprinkling in a finite slab,
conditional on the requested count. The slab covers 0<t<=5, |x_i|<=half_width
and the rapidity ball r<=eta_max. No periodic wrapping. The bounds select a
simulation frame. Only timelike future edges are admitted. Each query has
a finite set of velocity probes at its EXACT event. Probes are sources or
sinks only and cannot be used as intermediate vertices. This avoids the
bias of snapping endpoints to their closest available spacetime nodes.

The local edge scale d is the square root of the energy of a specified
interpolation (straight x, constant-speed H^n geodesic u). It upper bounds
the true endpoint geodesic distance and agrees infinitesimally. It is not
a global metric. Keep each d <= radius with probability exp(-d^2/radius^2)
by default, otherwise omit it. The cutoff makes candidate pruning exact.
The unit disk option keeps all eligible edges. Smaller radii require more
nodes. For equal expected interior degree scale N as radius^(-(2*n+1)).
"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from scipy.special import ellipk, ellipe

CRIT = np.pi / np.sqrt(2.0)
# count, radius, rapidity limit, spatial half width, probe count
DEFAULTS = {1: (18000, .43, 1.80, 2.60, 41),
            2: (10500, .72, 1.00, 1.40, 81),
            3: (8500, .85, .72, 1.05, 121)}
TIMES = (0.75, 1., 1.25, 1.5, 1.75, 2., CRIT, 2.5, 3., 3.5, 4., 4.5, 5.)
CAL = (1., 1.5, 2.)


def benchmark(tau, lam):
    """Unrestricted continuum fiber minimum and optimal endpoint rapidity.

    m=-sinh(a)^2. K(m), E(m) are complete elliptic integrals with
    parameter m. T/lambda=sqrt(2)*(2E-K), D/lambda=sqrt(2-4m)*K.
    These numbers never enter the random edge generator or path search.
    """
    z = tau / lam
    if z <= CRIT:
        return tau, 0.
    def residual(b):
        m = -b*b
        return np.sqrt(2.) * (2*ellipe(m) - ellipk(m)) - z
    b = brentq(residual, 0., z)
    return lam*np.sqrt(2+4*b*b)*ellipk(-b*b), np.arcsinh(b)


def velocities(rng, count, dim, cap):
    """Return unit timelike vectors and normal coordinates log_origin(u).

    Surface directions are uniform. Radial CDF is proportional to the
    integral of sinh(r)^(dim-1) dr. In 1D this is uniform signed rapidity.
    """
    if dim == 1:
        v = rng.uniform(-cap, cap, (count, 1))
        return np.hstack((np.cosh(v), np.sinh(v))), v
    p = rng.random(count)
    if dim == 2:
        r = 2*np.arcsinh(np.sqrt(p)*np.sinh(cap/2))
    else:
        # Monotone inversion by vectorized bisection. Stable at small r.
        def volume(x):
            return np.where(x < 1.e-3, (4/3)*x**3*(1+x*x/5),
                            np.sinh(2*x)-2*x)
        goal = p*volume(cap)
        lo, hi = np.zeros(count), np.full(count, cap)
        for _ in range(42):
            mid = (lo+hi)/2
            below = volume(mid) < goal
            lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
        r = (lo+hi)/2
    unit = rng.normal(size=(count, dim))
    unit /= np.linalg.norm(unit, axis=1)[:, None]
    u = np.column_stack((np.cosh(r), np.sinh(r)[:, None]*unit))
    return u, r[:, None]*unit


def mdot(a, b):
    return a[..., 0]*b[..., 0] - np.einsum('...i,...i->...', a[..., 1:], b[..., 1:])


def local_length_sq(dx, u, v, lam):
    """Analytic integrated energy on the interpolation described above."""
    c = np.maximum(1., mdot(u, v))
    h = np.arccosh(c)
    sh = np.sinh(h)/np.where(h == 0., 1., h)
    sh = np.where(h == 0., 1., sh)
    a, b = mdot(u, dx), mdot(v, dx)
    # Resolve dx along the midpoint and unit tangent of the velocity arc.
    q = (1+sh)*(a+b)**2/(2*(1+c))
    k = np.where(c-1 < 1.e-7, 1/6, (sh-1)/(2*np.maximum(c-1, 1.e-12)))
    return q + k*(a-b)**2 - mdot(dx, dx) + (lam*h)**2


def queries(cfg):
    # Same invariant intervals at a second boost for a frame-dependence check.
    out = [(t, 0.) for t in TIMES]
    if cfg.boost:
        out += [(t, cfg.boost) for t in TIMES
                if t*np.cosh(cfg.boost) <= 5 and t*np.sinh(cfg.boost) < cfg.half_width]
    return out


def sprinkle(cfg, rng):
    n, dim, k = cfg.nodes, cfg.dim, cfg.probes
    pairs = queries(cfg)
    count = n + k*(1+len(pairs))
    X = np.zeros((count, dim+1))
    X[:n, 0] = np.sort(rng.uniform(0, 5., n))
    X[:n, 1:] = rng.uniform(-cfg.half_width, cfg.half_width, (n, dim))
    for j, (tau, beta) in enumerate(pairs):
        X[n+(j+1)*k:n+(j+2)*k, :2] = tau*np.array([np.cosh(beta), np.sinh(beta)])
    U, V = velocities(rng, count, dim, cfg.eta_max)
    return X, U, V, pairs


def graph(cfg, rng, X, U, V, deadline):
    n, k, R = cfg.nodes, cfg.probes, cfg.radius
    # In normal coordinates, Euclidean velocity separation <= H distance.
    # The smallest spacetime metric eigenvalue is >= exp(-2*eta_max)
    # along the entire velocity geodesic (hyperbolic balls are convex).
    # Thus a Euclidean ball query in these scaled coordinates misses no edge.
    Z = np.column_stack((np.exp(-cfg.eta_max)*X, cfg.lam*V))
    tree = cKDTree(Z, leafsize=32)
    rows, cols, vals = [], [], []
    # Only interior nodes and source probes have outgoing edges.
    block = min(384, max(1, 1800000//len(X)))
    for start in range(0, n+k, block):
        if perf_counter() > deadline:
            raise TimeoutError
        stop = min(n+k, start+block)
        nearby = cKDTree(Z[start:stop]).sparse_distance_matrix(
            tree, R*(1+1e-12), output_type='coo_matrix')
        i, j = nearby.row+start, nearby.col
        mask = X[j, 0] > X[i, 0]
        i, j = i[mask], j[mask]
        dx = X[j]-X[i]
        mask = mdot(dx, dx) > 0.
        i, j, dx = i[mask], j[mask], dx[mask]
        d2 = local_length_sq(dx, U[i], U[j], cfg.lam)
        take = d2 <= R*R
        if cfg.kernel == 'gaussian':
            take &= rng.random(len(i)) < np.exp(-d2/(R*R))
        rows.append(i[take])
        cols.append(j[take])
        vals.append(np.sqrt(d2[take]))
    side = len(X)
    return csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(side, side))


def trace(pred, target):
    path = []
    while target >= 0:
        path.append(int(target))
        target = pred[target]
    return path[::-1]


def trial(cfg, number, deadline):
    rng = np.random.default_rng(np.random.SeedSequence([cfg.seed, number]))
    X, U, V, pairs = sprinkle(cfg, rng)
    G = graph(cfg, rng, X, U, V, deadline)
    n, k = cfg.nodes, cfg.probes
    sources = np.arange(n, n+k, dtype=np.int32)
    # min_only performs one multi-source search. All target probes are sinks.
    hops, ph, _ = dijkstra(G, directed=True, indices=sources, min_only=True,
                           unweighted=True, return_predecessors=True)
    dist, pw, _ = dijkstra(G, directed=True, indices=sources, min_only=True,
                           return_predecessors=True)
    results, paths = [], []
    degree = np.count_nonzero(G.indices[:G.indptr[n]] < n)/n
    for j, (tau, beta) in enumerate(pairs):
        left = n+(j+1)*k
        th = left+np.argmin(hops[left:left+k])
        tw = left+np.argmin(dist[left:left+k])
        theory, amp = benchmark(tau, cfg.lam)
        found = np.isfinite(hops[th])
        if found and (dist[tw]+1e-8 < theory or hops[th]*cfg.radius+1e-8 < dist[tw]):
            raise ArithmeticError("Path violates the predicted lower bound. Inspect the model.")
        result = dict(trial=number, tau=tau, boost=beta, theory=theory,
                      amplitude=amp, reachable=int(found), hops=int(hops[th]) if found else None,
                      weighted=float(dist[tw]) if found else None, degree=degree)
        results.append(result)
        if found and number == 0:
            for method, target, pred in [('hops', th, ph), ('weighted', tw, pw)]:
                for index, node in enumerate(trace(pred, target)):
                    paths.append([tau, beta, method, index, int(node), *X[node], *U[node]])
    return results, paths


def summarize(cfg, rows):
    # A single length per hop, fitted through zero on designated rest queries.
    # This is only a conversion for plotting. Keep original counts everywhere.
    from collections import defaultdict
    groups = defaultdict(list)
    for r in rows:
        groups[r['tau'], r['boost']].append(r)
    ref = [r for r in rows if r['reachable'] and r['boost'] == 0 and r['tau'] in CAL
           and r['tau'] <= CRIT*cfg.lam]
    scale = (sum(r['tau']*r['hops'] for r in ref)/sum(r['hops']**2 for r in ref)
             if ref else None)
    summary = []
    for (t, beta), group in groups.items():
        head = group[0]
        amp = head['amplitude']
        # Both spatial directions are equivalent in the rest frame.
        # Rest excursion integral gives sqrt(2)*lambda*sinh(a).
        # For a boost along axis 1 use one collinear optimal arc as a witness.
        # A failure here need not rule out a rotated arc when dim>1.
        peak = t*np.sinh(beta)
        if amp > beta/2:
            h = np.cosh(2*amp)
            from scipy.integrate import quad
            # Backward distance from the endpoint to the turning point.
            b = np.sinh(amp)
            low = np.arcsin(np.sinh(beta/2)/b)
            def integrand(z):
                y = b*np.sin(z)
                return np.sinh(2*np.arcsinh(y)-beta)/np.sqrt(2*(1+y*y))
            peak += cfg.lam*quad(integrand, low, np.pi/2)[0]
        data = dict(tau=t, boost=beta, theory=head['theory'], amplitude=amp,
                    collinear_peak_x=peak, collinear_peak_rapidity=amp+beta,
                    collinear_fits=int(amp+beta <= cfg.eta_max and peak <= cfg.half_width),
                    calibration=int(beta == 0 and t in CAL and t <= CRIT*cfg.lam),
                    trials=len(group), connected=sum(r['reachable'] for r in group))
        for key in ['hops', 'weighted']:
            v = [r[key] for r in group if r['reachable']]
            data[key+'_mean'] = float(np.mean(v)) if v else None
            data[key+'_sd'] = float(np.std(v, ddof=1)) if len(v)>1 else None
        data['scaled_hops'] = scale*data['hops_mean'] if scale and data['connected'] else None
        summary.append(data)
    return scale, summary


def save_csv(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def draw(cfg, summary, scale, paths, count):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    dark, teal, gold, red = '#183153', '#007d78', '#b15213', '#9b3554'
    plt.rcParams.update({'font.size':10, 'axes.spines.top':False, 'axes.spines.right':False,
                         'text.color':dark, 'axes.labelcolor':dark, 'axes.titleweight':'bold',
                         'axes.titlelocation':'left', 'axes.titlepad':11})
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.8))
    fig.subplots_adjust(left=.085, right=.965, bottom=.13, top=.861, wspace=.24, hspace=.40)
    fig.text(.083, .947, f"Directed lattice in 1+{cfg.dim} spacetime dimensions",
             weight='bold', size=20)
    fig.text(.084, .902, f"{count} independent graphs    /    {cfg.nodes:,} interior nodes each"
             f"    /    λ = {cfg.lam:g}    /    edge cutoff = {cfg.radius:g}    /    rapidity cap = {cfg.eta_max:g}",
             fontsize=11)
    a, b, c, d = axes.ravel()
    for ax in axes.ravel():
        ax.grid(True, color='#e2e8ee', lw=.8)
        ax.set_axisbelow(True)
    a.set_title("Minimum directed hops")
    b.set_title("Graph distances and continuum prediction")
    c.set_title("Weighted distance above prediction")
    d.set_title("Example path on the first graph")
    for ax in (a,b,c):
        ax.set_xlabel("Minkowski proper time T")
        if CRIT*cfg.lam <= 5:
            ax.axvline(CRIT*cfg.lam, color=red, ls=':', lw=1.6)
        ax.set_xlim(0, 5.18)
    a.set_ylabel("Hops")
    a.yaxis.set_major_locator(MaxNLocator(integer=True))
    b.set_ylabel("Length")
    c.set_ylabel("Mean excess (%)")
    x = np.linspace(0,5,201)
    y = [benchmark(t, cfg.lam)[0] for t in x]
    b.plot(x,x,'--',color='#8996a4',label='T')
    b.plot(x,y,color=dark,lw=2,label='Continuum')
    b.set_ylim(bottom=0)
    for beta, color in [(0.,teal), (cfg.boost,gold)][:1+int(bool(cfg.boost))]:
        vals = [r for r in summary if r['boost']==beta and r['connected']]
        if not vals:
            continue
        t = [r['tau'] for r in vals]
        label = 'Rest' if not beta else f'Boost {beta:g}'
        a.errorbar(t, [r['hops_mean'] for r in vals], yerr=[r['hops_sd'] or 0 for r in vals],
                   fmt='o-', color=color, capsize=3, ms=4, label=label)
        diff = [100*(r['weighted_mean']/r['theory']-1) for r in vals]
        c.plot(t, diff, '-', color=color, label=label)
        for r, err in zip(vals, diff):
            c.plot(r['tau'],err,'o',mec=color,mfc=color if r['collinear_fits'] else 'white',ms=6)
        if not beta:
            b.plot(t, [r['weighted_mean'] for r in vals], 'o',color=teal, ms=5, label='Weighted, rest')
            if scale:
                b.plot(t,[r['scaled_hops'] for r in vals],'^',color=gold,ms=5,label='Scaled hops, rest')
    chosen = max((p[0] for p in paths if p[1]==0), default=None)
    if chosen:
        for method, color in [('weighted',teal), ('hops',gold)]:
            seq = np.array([p[5:5+cfg.dim+1] for p in paths
                            if p[0]==chosen and p[1]==0 and p[2]==method])
            d.plot(seq[:,0],seq[:,1], 'o-',ms=4, color=color, label=method.capitalize())
        d.set_xlabel("Coordinate time")
        d.set_ylabel("First spatial coordinate")
        d.axhline(0, color=dark, lw=1, ls='--')
    else:
        d.text(.5,.5,'No reachable rest query',ha='center',transform=d.transAxes)
    for ax in axes.ravel():
        if ax.get_legend_handles_labels()[0]:
            ax.legend(frameon=False, fontsize=9, loc='best')
    fig.text(.083,.057, "Dotted line marks T = πλ/√2. Bars show one sample SD. Open circles mark cases where the collinear optimum exceeds the box.", fontsize=9)
    fig.text(.083,.031, "Means use reachable pairs only. The hop conversion uses selected rest queries below the threshold. See summary.csv for coverage.", fontsize=9)
    fig.savefig(cfg.out/'comparison.png', dpi=155, facecolor='white')
    plt.close(fig)


def self_test():
    rng = np.random.default_rng(567)
    for dim in (1,2,3):
        u, v = velocities(rng, 1000, dim, 1.7)
        np.testing.assert_allclose(mdot(u,u),1.,atol=1e-12)
        np.testing.assert_allclose(local_length_sq(2*u,u,u,1),4.,atol=1e-11)
        # Compare integrated energies to numerical quadrature at random pairs.
        a, b = u[:30], u[30:60]
        h = np.arccosh(mdot(a,b))[:,None]
        dx = 0.3*u[60:90]
        val = h[:,0]**2
        z,w = np.polynomial.legendre.leggauss(20)
        for t, weight in zip((z+1)/2,w/2):
            f = (a*np.sinh((1-t)*h)+b*np.sinh(t*h))/np.sinh(h)
            val += weight*(2*mdot(dx,f)**2-mdot(dx,dx))
        np.testing.assert_allclose(val,local_length_sq(dx,a,b,1.),rtol=1e-9)
        # Check candidate pruning and causality against exhaustive enumeration.
        cfg = argparse.Namespace(dim=dim,nodes=200,eta_max=.8,half_width=1.,lam=1.,
                                 boost=.35,probes=5,radius=1.4,kernel='disk')
        X,U,V,_ = sprinkle(cfg,rng)
        G = graph(cfg,rng,X,U,V,float('inf')).toarray()
        i,j = np.indices(G.shape)
        dx = X[j]-X[i]
        good = (dx[...,0]>0) & (mdot(dx,dx)>0) & (i < cfg.nodes+cfg.probes)
        good &= local_length_sq(dx,U[i],U[j],1.) <= cfg.radius**2
        np.testing.assert_array_equal(G>0,good)
    np.testing.assert_allclose(benchmark(5.,1.), (3.907278766,1.251556870),rtol=1e-8)
    assert benchmark(2,1)==(2,0)
    print("Passed in 1+1, 1+2 and 1+3: H sampling norm, edge energy, directed adjacency and continuum checks.")


def main():
    start = perf_counter()
    p = argparse.ArgumentParser(description="Measure directed graph distance over velocity fibers.",
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--dim', type=int, choices=[1,2,3], default=1, help='spatial dimensions')
    p.add_argument('--seconds',type=float, default=60, help='approximate run budget including plots')
    p.add_argument('--trials',type=int, help='override timer with an exact graph count')
    p.add_argument('--seed', type=int, default=42, help='reproducible graph sequence')
    p.add_argument('--lambda',dest='lam',type=float,default=1.,help='length per unit rapidity')
    p.add_argument('--nodes',type=int,help='interior count, defaults by dimension')
    p.add_argument('--radius',type=float,help='hard cutoff in local length')
    p.add_argument('--eta-max',type=float,help='rapidity ball radius')
    p.add_argument('--half-width',type=float,help='half width of spatial box per axis')
    p.add_argument('--probes',type=int,help='random velocity samples per endpoint')
    p.add_argument('--boost',type=float,default=.35,help='second query rapidity, 0 disables')
    p.add_argument('--kernel',choices=['gaussian','disk'],default='gaussian',help='edge rule')
    p.add_argument('--out',type=Path,help='new output directory, default timestamped')
    p.add_argument('--no-plot',action='store_true',help='write data only')
    p.add_argument('--self-test',action='store_true',help='check the implementation and exit')
    cfg = p.parse_args()
    if cfg.self_test:
        self_test()
        return
    for key, default in zip(('nodes','radius','eta_max','half_width','probes'),DEFAULTS[cfg.dim]):
        if getattr(cfg,key) is None:
            setattr(cfg,key,default)
    for key in ('nodes','radius','eta_max','half_width','probes','lam','seconds','trials'):
        v = getattr(cfg,key)
        if v is not None and not (v > 0 and math.isfinite(v)):
            p.error(key+' must be positive and finite')
    if cfg.seed<0 or not 0<=cfg.boost<=6 or not 0<cfg.eta_max<=6:
        p.error('require seed >= 0, boost in [0,6] and eta-max in (0,6] for numerical stability')
    if cfg.out is None:
        from datetime import datetime
        cfg.out = Path(datetime.now().strftime('lattice_%Y%m%d_%H%M%S_%f'))
    if cfg.out.exists():
        p.error('output path already exists. Choose a new --out directory.')
    deadline = (float('inf') if cfg.trials else
                start+max(.5,cfg.seconds-(.15 if cfg.no_plot else 2.0)))
    print(f"1+{cfg.dim} | {cfg.nodes:,} nodes | λ={cfg.lam:g} | threshold {CRIT*cfg.lam:.4f}"
          f" | {len(queries(cfg))} endpoint pairs per graph",flush=True)
    if cfg.boost and not any(b for _, b in queries(cfg)):
        print("No boosted query fits in this box.")
    runs, rows, paths = 0, [], []
    try:
        while (runs < cfg.trials if cfg.trials else perf_counter() < deadline):
            part, seq = trial(cfg, runs, deadline)
            rows.extend(part)
            paths.extend(seq)
            runs += 1
            print(f"Graph {runs:3d}  {perf_counter()-start:6.1f}s   mean out-degree {part[0]['degree']:.2f}"
                  f"   reached {sum(r['reachable'] for r in part)}/{len(part)}", flush=True)
    except (TimeoutError, KeyboardInterrupt):
        print("Stopped sampling. Keeping complete graphs.")
    if not runs:
        sys.exit("No complete graph. Reduce --nodes or increase --seconds.")
    scale, summary = summarize(cfg,rows)
    cfg.out.mkdir(parents=True,exist_ok=False)
    save_csv(cfg.out/'trials.csv', rows)
    save_csv(cfg.out/'summary.csv',summary)
    with (cfg.out/'paths.csv').open('w',newline='',encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['tau','boost','method','step','node','t']+
                   [f'x{i+1}' for i in range(cfg.dim)]+[f'u{i}' for i in range(cfg.dim+1)])
        w.writerows(paths)
    settings = dict(vars(cfg), out=str(cfg.out), completed=runs, length_per_hop=scale,
                    numpy=np.__version__, python=sys.version, critical_tau=CRIT*cfg.lam)
    import scipy
    settings['scipy'] = scipy.__version__
    (cfg.out/'settings.json').write_text(json.dumps(settings,indent=2),encoding='utf-8')
    print("Rest queries (* collinear continuum path outside window)")
    print("      T  theory   hops   weighted   reached")
    for r in summary:
        if r['boost']==0:
            def fmt(v):
                return '   -- ' if v is None else f'{v:6.3f}'
            print(f"{r['tau']:7.3f} {r['theory']:7.3f} {fmt(r['hops_mean'])}  {fmt(r['weighted_mean'])}"
                  f"   {r['connected']:3d}/{runs}"+(' *' if not r['collinear_fits'] else ''))
    print('Fitted length per hop:',scale)
    if not cfg.no_plot:
        draw(cfg,summary,scale,paths,runs)
    print(f"Finished in {perf_counter()-start:.1f}s. Results in {cfg.out.resolve()}")


if __name__ == '__main__':
    main()
