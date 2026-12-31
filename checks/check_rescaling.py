"""Recompute the exploratory checks of the scale factor in Paper I.

Reads CSV data only, with no imports from the Paper I review archive.
Run with Python >=3.10. The optional --lp check needs SciPy.
"""
import argparse
import csv
from math import exp, fsum, isclose, pi, sqrt
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parent
SAMPLES = {"grid9000": 94, "grid18000": 96, "grid36000": 92,
           "grid72000": 70, "new9000": 32}
TRAIN, EVAL = "grid9000", "new9000"
DEGREES = (3, 5, 8)
TIMES = (.75, 1., 1.25, 1.5, 1.75, 2., pi/sqrt(2), 2.5, 3., 3.5, 4., 4.5, 5.)
FIT = (1., 1.5, 2.)
TEST = tuple(t for t in TIMES if t not in FIT)
MATCH = tuple(t for t in TEST if t < 5)
SETS = {"all_13": TIMES, "untrained_10": TEST,
        "without_2_and_5": tuple(t for t in TIMES if t not in (2., 5.)),
        "untrained_without_5": MATCH, "published_pair": (2., 5.)}


def read_csv(path):
    with path.open(newline='', encoding='utf-8') as f:
        yield from csv.DictReader(f)


def write_csv(folder, filename, rows):
    with (folder / filename).open('w', newline='', encoding='utf-8') as stream:
        w = csv.DictWriter(stream, list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def check(a, b, tol=1e-10):
    if not isclose(a, b, rel_tol=0, abs_tol=tol):
        raise ValueError(f"mismatch: {a} vs {b}")


def read_sample(src, name, n, theory):
    w, hops, wide = {}, {}, {}
    for row in read_csv(HERE / 'data' / (name + '.csv')):
        j, d = int(row['trial']), int(row['target'])
        t, b = float(row['tau']), float(row['boost'])
        v, h = float(row['weighted']), int(row['hops'])
        assert d in DEGREES and 0 <= j < n and t in TIMES
        assert b == 0 or (b == .35 and t < 5)
        assert (j, d, t, b) not in w and int(row['reachable']) == 1
        check(theory.setdefault(t, float(row['theory'])), float(row['theory']))
        assert theory[t]-1e-10 <= v <= h*float(row['radius'])+1e-10
        w[j, d, t, b], hops[j, d, t, b] = v, h
    assert len(w) == n * 3 * 25
    for row in read_csv(src / (name + '_paired.csv')):
        j, d = int(row['trial']), int(row['degree'])
        t, b = float(row['T']), float(row['beta'])
        key = j, d, t, b
        assert row['sample'] == name and key not in wide
        check(float(row['W_original']), w[key])
        check(float(row['f']), theory[t])
        check(int(row['H_original']), hops[key], 0.)
        wide[key] = float(row['W_wide'])
        assert wide[key] <= w[key]+1e-10
        assert -.5*t*exp(-b) >= -2.6 and .5*t*exp(b) <= 3.25
        if .5*t*exp(b) < 2.6:
            check(wide[key], w[key])
            check(int(row['H_wide']), hops[key], 0.)
    assert w.keys() == wide.keys()
    return w, wide


def minimax(a, lp):
    """Worst absolute error for k*a[t] relative to unity."""
    low, high = min(a, key=a.get), max(a, key=a.get)
    m, M = a[low], a[high]
    assert 0 < m <= M
    k, error = 2/(M+m), (M-m)/(M+m)
    check(max(abs(k*x-1) for x in a.values()), error, 1e-14)
    if lp:
        from scipy.optimize import linprog
        rows = [[s*x, -1.] for x in a.values() for s in (1., -1.)]
        solution = linprog([0., 1.], A_ub=rows, b_ub=[1., -1.]*len(a))
        assert solution.success
        check(solution.x[0], k)
        check(solution.x[1], error)
    return k, 100*error, low, high


def main():
    if not __debug__:
        raise SystemExit('Please enable Python assertions, omitting -O.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=HERE/'results')
    parser.add_argument('--out', type=Path, default=HERE/'results')
    parser.add_argument('--lp', action='store_true', help='Verify by linear programming')
    args = parser.parse_args()
    src = args.inputs
    args.out.mkdir(parents=True, exist_ok=True)
    f, fit, full, profiles, boosted = {}, {}, [], [], []
    pooled = {t: [] for t in (4., 4.5)}
    published = {int(r['target']):r for r in read_csv(src/'two_point.csv')}
    for name, n in SAMPLES.items():
        w, wide = read_sample(src, name, n, f)
        for d in DEGREES:
            def avg(data, t, b=0.):
                return fmean(data[j,d,t,b] for j in range(n))
            mu = {t:avg(w,t) for t in TIMES}
            if name == TRAIN:
                values = [(t,w[j,d,t,0.]) for j in range(n) for t in FIT]
                fit[d] = fsum(t*v for t,v in values)/fsum(v*v for t,v in values)
            for t in pooled:
                for j in range(n):
                    r = w[j,d,t,0.]
                    before, after = w[j,d,t,.35], wide[j,d,t,.35]
                    pooled[t].append((100*(before-r)/f[t], 100*(after-r)/f[t],
                                      int(before-after > 1e-10)))
            for label, ts in SETS.items():
                kf, ef, flo, fhi = minimax({t:mu[t]/f[t] for t in ts}, args.lp)
                kt, et, tlo, thi = minimax({t:mu[t]/t for t in ts}, args.lp)
                item = dict(sample=name, degree=d, time_set=label, count=len(ts),
                            best_k_f=kf, best_worst_f_pct=ef, f_argmin_ratio=flo,
                            f_argmax_ratio=fhi, best_k_linear=kt,
                            best_worst_linear_pct=et, linear_argmin_ratio=tlo,
                            linear_argmax_ratio=thi, training_k='', frozen_worst_f_pct='',
                            frozen_worst_T='', linear_minimax_minus_frozen_f_pp='')
                if name == EVAL:
                    if label == 'published_pair':
                        check(ef, float(published[d]['minimax_f_pct']))
                        check(et, float(published[d]['minimax_T_pct']))
                    delta = {t:100*abs(fit[d]*mu[t]/f[t]-1) for t in ts}
                    worst_t = max(delta, key=delta.get)
                    worst = delta[worst_t]
                    item.update(training_k=fit[d], frozen_worst_f_pct=worst,
                                frozen_worst_T=worst_t, linear_minimax_minus_frozen_f_pp=et-worst)
                    print(f"{d} {label:22}  f best {ef:7.4f}  f frozen {worst:7.4f}  linear best {et:7.4f}")
                full.append(item)
            if name != EVAL:
                continue
            k = fit[d]
            for t in TIMES:
                profiles.append(dict(degree=d, T=t, f=f[t], mean_W=mu[t], training_k=k,
                                     adjusted_mean=k*mu[t], signed_f_pct=100*(k*mu[t]/f[t]-1),
                                     signed_linear_pct=100*(k*mu[t]/t-1)))
            for label, data in [('original', w), ('expanded', wide)]:
                mov = {t:k*avg(data,t,.35) for t in MATCH}
                boosted.append(dict(degree=d, box=label,
                    rest_f_pct=100*fmean(abs(k*mu[t]/f[t]-1) for t in MATCH),
                    boosted_f_pct=100*fmean(abs(mov[t]/f[t]-1) for t in MATCH),
                    boosted_linear_pct=100*fmean(abs(mov[t]/t-1) for t in MATCH),
                    mean_abs_shift_pct=100*fmean(abs(mov[t]-k*mu[t])/f[t] for t in MATCH)))
    control = []
    for r in read_csv(src/'paired_boost.csv'):
        if r['sample'] != 'combined' or r['degree'] != 'all':
            continue
        t = float(r['T'])
        # All three degrees have equal weight in each draw. Use paired points
        # here and carry over only the archived draw-bootstrap endpoints.
        before, after, hit = zip(*pooled[t])
        check(len(hit), 3*sum(SAMPLES.values()), 0)
        check(fmean(before), float(r['before']))
        check(fmean(after), float(r['after']))
        check(fmean(before)-fmean(after), float(r['drop']))
        control.append(dict(T=t,left=-t*exp(-.35)/2,right=t*exp(.35)/2,
                            queries=len(hit),lower=sum(hit),before_pct=fmean(before),
                            after_pct=fmean(after),archived_after_lo_pct=r['after_lo'],
                            archived_after_hi_pct=r['after_hi'],drop_pp=fmean(before)-fmean(after),
                            archived_drop_lo_pp=r['drop_lo'],archived_drop_hi_pp=r['drop_hi']))
    assert len(control) == 2
    write_csv(args.out, 'minimax.csv', full)
    write_csv(args.out, 'evaluation_means.csv', profiles)
    write_csv(args.out, 'matched_boosts.csv', boosted)
    write_csv(args.out, 'boundary.csv', control)
    print(f"Validated {len(full)*2} minimax fits" + (" by linear programming." if args.lp else "."))
    print("Updated the rescaling and spatial-boundary tables.")


if __name__ == '__main__':
    main()
