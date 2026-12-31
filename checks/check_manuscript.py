"""Check Paper I plots, tables and reported numbers against the regenerated results."""
from pathlib import Path
import csv, re
import numpy as np
from law_scores import DEG, SIZES, load, T, F, TRAIN, POST, OUT
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sources = sorted(ROOT.glob('Paper_I_v*.tex'))
if len(sources) != 1:
    raise SystemExit('Expected one Paper_I_v*.tex in the package root. Use a clean release directory.')
source = sources[0]
md = source.with_suffix('.md').read_text(encoding='utf-8')
tex = source.read_text(encoding='utf-8')
sup = (ROOT / 'Numerical_Supplement.tex').read_text(encoding='utf-8')
version = source.stem.split('_')[2]
assert version.startswith('v') and version[1:]
assert all('Version ' + version[1:] in document for document in (md, tex))
assert r'Numerical supplement\quad ' + version + '}' in sup
def get(name):
    with (OUT/name).open() as fp:return list(csv.DictReader(fp))
def rowcheck(row):
    row=list(map(str,row))
    assert ' & '.join(row)+r'\\' in tex, row
    assert '| '+' | '.join(row)+' |' in md, row
def formatted(r,keys,n):
    return [format(float(r[k]),'.'+str(n)+'f') for k in keys.split()]
for txt in [md,tex,sup]:
    assert 'Astra Meridian' in txt and 'Garrett N. Evans' in txt
    assert 'v0.3' not in txt and '@@' not in txt and '??' not in txt
assert (OUT/'profiles.tex').read_text().strip() in tex
assert len(get('profiles.csv'))==4*3*13
profiles=get('profiles.csv')
for j in range(3):
    for i in range(13):
        obs=[profiles[39*j+13*d+i] for d in range(3)]
        vals=[format(float(r['B']),'.4f') for r in obs]
        assert ' | '.join(vals)+' | '+format(F[i]/T[i],'.4f')+' |' in md
for j,row in enumerate(get('two_point.csv')):
    for n,key in [(6,'W2 W5 B5'),(5,'k_f k_T'),(2,'minimax_f_pct minimax_T_pct')]:
        for val in formatted(row,key,n):assert val in sup
scores=get('scores.csv')
for j,d in enumerate(DEG):
    r=get('paired_difference.csv')[j]
    dval,lo,hi=formatted(r,'B5_same_edges_minus_fiber p025 p975',4)
    rowcheck([d,*[format(float(scores[i*3+j]['B5']),'.4f') for i in [0,2,1]],f'{dval} [{lo}, {hi}]'])
    for group in range(4):
        rec=scores[3*group+j]
        vals=[d,*formatted(rec,'eval_degree',3),*formatted(rec,'k',5),
              *formatted(rec,'B5',4),*formatted(rec,'Mf MT',2)]
        assert ' & '.join(map(str,vals))+r'\\' in sup
for r in get('minimax.csv'):
    if r['sample']!='new9000' or r['time_set'] not in ['all_13','untrained_10','untrained_without_5']:continue
    row=[r['degree'],*formatted(r,'best_worst_f_pct frozen_worst_f_pct best_worst_linear_pct',2)]
    assert ' & '.join(row)+r'\\' in sup
    if r['time_set']=='all_13':rowcheck(row)
for r in get('paired_ratios.csv'):
    for k in ['difference','p025','p975']:assert f"{float(r[k]):.5f}" in sup
for r in get('paired_boost.csv')[-2:]:
    for val in formatted(r,'after after_lo after_hi',3):
        assert val in tex and val in md and val in sup
for r in get('comparison.csv'):
    if r['scale']=='raw' and r['sample'] in ('grid9000','grid72000'):
        assert formatted(r,'shape_ratio',4)[0] in md
for r in get('paired_errors.csv'):
    if r['sample'] in ('grid9000','grid72000'):
        assert formatted(r,'M_rawW',2)[0] in md
for r in get('intervals.csv'):
    if r['sample']=='new9000' and r['degree']=='5' and r['scale']=='raw' and r['statistic']=='post_gap_common':
        for val in formatted(r,'estimate p025 p975',3):assert val in tex and val in sup and val in md
A=np.array([float(s['B']) for s in profiles]).reshape(4,3,13)
assert max(abs(A[0,:,:7]-1).ravel()) <= .0168
assert max(abs(A[2,:,-1]-1)) < .004
assert np.all((1-A[0,:,-1]>.17)&(1-A[0,:,-1]<.2))
x=load('grid9000')[0]
y=load('new9000')[0]
Z=x[:,:,:13][:,:,TRAIN]
k=(Z*T[TRAIN]).sum(axis=(0,2))/(Z*Z).sum(axis=(0,2))
mean=y[:,:,:13].mean(axis=0)
def score(g,c,mask):
    z=c[:,None]*mean
    return np.mean(abs(z[:,mask]-g[mask])/g[mask],axis=1)*100.
assert np.allclose(F[~POST],T[~POST])
mf,mt=score(F,k,POST),score(T,k,POST)
rf,rt=score(F,np.ones(3),POST),score(T,np.ones(3),POST)
assert np.allclose(score(T,k,~TRAIN)-score(F,k,~TRAIN),.6*(mt-mf))
for j,d in enumerate(DEG):
    def interval(q):
        return next(r for r in get('intervals.csv') if r['sample']=='new9000' and r['degree']==str(d)
                    and r['scale']=='transfer_joint' and r['statistic']==q)
    a,b=[interval(m+'_gap') for m in ('post','test')]
    for key in ('estimate','p025','p975'):
        assert abs(.6*float(a[key])-float(b[key]))<1.e-10
    assert abs(float(a['estimate'])-(mt[j]-mf[j]))<1.e-10
    row=[str(d),*['%.2f'%v[j] for v in (rf,rt,mf,mt)],'%.2f [%.2f, %.2f]'%(mt[j]-mf[j],float(a['p025']),float(a['p975']))]
    rowcheck(row)
    assert ' & '.join(row) in tex
    assert '%.5f'%k[j] in tex and '%.5f'%k[j] in md
b=get('paired_boost.csv')[-1]
for field in ['before','after','drop','drop_lo','drop_hi']:
    n='%.3f'%float(b[field])
    assert n in tex and n in md and n in sup
assert list(map(int,re.findall(r'\\tag\{(\d+)\}',md)))==list(range(1,12))
assert md.count(r'\(')==md.count(r'\)') and md.count('$$')%2==0
for r in get('window_summary.csv')[-2:]:
    assert r['lower_W']+' / 1,152' in sup and r['lower_H']+' / 1,152' in sup
for filename in ['response.csv','arc.csv']:
    p=np.loadtxt(HERE/filename,delimiter=',',skiprows=1)
    if filename=='arc.csv':p=p[::2,1::-1]
    coords=' '.join('({:.5f},{:.5f})'.format(*v) for v in p)
    assert coords in tex
with (HERE/'inverse.csv').open() as f:
    for i,r in enumerate(csv.DictReader(f)):
        nums=[format(float(r[k]),'.6f' if k!='ds_dD' else '.4f') for k in ('a','D','ds_dD')]
        if i==0:nums[0]='0'
        assert '&'.join(nums) in tex and ' | '.join(nums) in md
print('Manuscript checks passed for the two distance plots, profiles, controls, score tables, rescaling, intervals, window effects and inverse table.')
