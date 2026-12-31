"""Create the numerical supplement source from the recalculated tables."""
import csv
from pathlib import Path
from law_scores import SIZES, DEG
ROOT=Path(__file__).resolve().parent
R=ROOT/'results'
def read(name):
    with name.open() as f: return list(csv.DictReader(f))
def index(data, cols):
    return {tuple(d[k] for k in cols.split()):d for d in data}
scores=index(read(R/'comparison.csv'),'sample degree scale')
total=index(read(R/'paired_errors.csv'),'sample degree')
base=index(read(ROOT/'summary.csv'),'sample target')
two=read(R/'two_point.csv')
interval=index(read(R/'intervals.csv'),'sample degree scale statistic')
windows=read(R/'window_summary.csv')[-2:]
tableout={}
def table(label,fmt,head,rows,space='6pt'):
    n=len(fmt)
    assert len(head)==n and all(len(row)==n for row in rows if row is not None)
    a=[r'\begin{center}\small\setlength{\tabcolsep}{'+space+r'}',r'\begin{tabular}{'+fmt+'}',r'\toprule',' & '.join(head)+r'\\',r'\midrule']
    for row in rows: a.append(' & '.join(map(str,row))+r'\\' if row else r'\addlinespace[4pt]')
    a.extend([r'\bottomrule',r'\end{tabular}',r'\end{center}'])
    tableout[label]='\n'.join(a)
def num(row,keys,n=2):
    return [f'{float(row[k]):.{n}f}' for k in keys.split()]
def signed(row,key,n=3):
    return '$'+format(float(row[key]),'+.'+str(n)+'f')+'$'
def limits(row,field='',n=2):
    keys=[field+x for x in ('','_lo','_hi')] if field else ['estimate','p025','p975']
    a,b,c=[format(float(row[k]),'.'+str(n)+'f') for k in keys]
    return '$'+a+r'\ [ '+b+', '+c+']$'
def lab(name):
    return f'{int(name[4:]):,}' if name.startswith('grid') else '9,000 (E)'
def grab(name,d,key='raw'):
    return scores[name,str(d),key]
rows=[]
for name,count in SIZES.items():
    rows.append([lab(name),count,*num(base[name,'3'],'cutoff',6),*[num(grab(name,j),'actual_degree',3)[0] for j in DEG],
                 *[num(grab(name,j),'shape_ratio',4)[0] for j in DEG]])
table('design','lrrrrrrrr',[r'$N$','Draws',r'$R$',r'$\bar d_3$',r'$\bar d_5$',r'$\bar d_8$',r'$B_3$',r'$B_5$',r'$B_8$'],rows,'5.1pt')
rows=[[row['target'],*num(row,'W2 W5 B5',6),*num(row,'k_f',5),*num(row,'minimax_f_pct'),*num(row,'k_T',5),*num(row,'minimax_T_pct')] for row in two]
table('minimax','rrrrrrrr',['Degree',r'$\overline W(2)$',r'$\overline W(5)$',r'$B(5)$',r'$k_f^*$',r'$E_f^*$ (\%)',r'$k_T^*$',r'$E_T^*$ (\%)'],rows,'5pt')
rows=[]
for name,count in SIZES.items():
    if rows: rows.append(None)
    for j in DEG:
        r=grab(name,j)
        z=grab(name,j,'frozen' if name=='new9000' else 'fit')
        rows.append([lab(name) if j==3 else '',j,*num(r,'post_Mf post_MT'),signed(r,'post_gap_common'),*num(z,'k',5),
                     *num(z,'post_Mf post_MT'),signed(z,'post_gap_common',2)])
table('six','lrrrrrrrr',['Sample','Deg.',r'$M_f(1)$',r'$M_T(1)$',r'$\Delta_*(1)$',r'$k$',r'$M_f(k)$',r'$M_T(k)$',r'$\Delta_*(k)$'],rows,'5pt')
rows=[]
for j in DEG:
    a=grab('new9000',j)
    y=grab('new9000',j,'frozen')
    z=interval['new9000',str(j),'transfer_joint','test_gap']
    rows.append([j,*num(a,'test_Mf test_MT'),*num(y,'test_Mf test_MT'),limits(z)])
table('ten','rrrrrl',['Degree',r'Raw $M_f$',r'Raw $M_T$',r'Fitted $M_f$',r'Fitted $M_T$',r'Fitted $\Delta_{10}$ [95\%]'],rows,'7pt')
rows=[]
for name,count in SIZES.items():
    if rows: rows.append(None)
    for j in DEG:
        b=base[name,str(j)]
        s=total[name,str(j)]
        rows.append([lab(name) if j==3 else '',j,*num(b,'kH kW',5),*num(s,'M_H M_rawW M_W I_H I_W')])
table('hops','lrrrrrrrr',['Sample','Deg.',r'$k_H$',r'$k_W$',r'$M_H$',r'Raw $M_W$',r'$M_W$',r'$I_H$',r'$I_W$'],rows,'6.2pt')
rows=[]
for j in DEG:
    s=total['transfer',str(j)]
    rows.append([j,*num(s,'M_H M_W'),limits(s,'M_H_minus_W'),*num(s,'I_H I_W'),limits(s,'I_H_minus_W')])
table('transfer','rrrlrrl',['Deg.',r'$M_H$',r'$M_W$',r'$M_H-M_W$ [95\%]',r'$I_H$',r'$I_W$',r'$I_H-I_W$ [95\%]'],rows,'6pt')
rows=[]
for j in DEG:
    y=grab('new9000',j,'frozen')
    rows.append([j,*num(y,'matched_rest_Mf matched_boost_Mf matched_boost_MT paired_abs_shift')])
table('boost','rrrrr',['Degree',r'Rest $M_f$',r'Boosted $M_f$',r'Boosted $M_T$',r'Mean absolute shift'],rows,'9pt')
rows=[]
for d in windows:
    assert d['sample']=='combined' and d['degree']=='all'
    u,v,w=num(d,'mean_delta_pct_f p025 p975',3)
    rows.append([d['T'],*[signed(d,k) for k in ['mean_old_minus_rest_pct_f','mean_wide_minus_rest_pct_f']],
                 f'{u} [{v}, {w}]',d['lower_W']+' / 1,152',d['lower_H']+' / 1,152'])
table('window','rrrlrr',[r'$T$','Original','Wider',r'Drop [95\%]',r'Lower $W$',r'Fewer hops'],rows,'7pt')
rows=[]
data=read(R/'scores.csv')
for i,label in [(0,'Fiber graph'),(2,'Same edges'),(1,'Matched degree'),(3,'Adjusted cutoff')]:
    if rows:rows.append(None)
    for j in range(3):
        r=data[i*3+j]
        assert int(r['degree'])==DEG[j]
        rows.append([label if not j else '',r['degree'],*num(r,'eval_degree',3),*num(r,'k',5),
                     *num(r,'B5',4),*num(r,'Mf MT')])
table('controls','lrrrrrr',['Design','Target','Observed',r'$k_0$',r'$B(5)$',r'$M_f(k_0)$',r'$M_T(k_0)$'],rows,'6pt')
rows=[]
data=index(read(R/'minimax.csv'),'sample degree time_set')
for name,label in [('all_13','All 13'),('untrained_10','Ten test times'),('untrained_without_5','Nine test times')]:
    if rows:rows.append(None)
    for d in DEG:
        r=data['new9000',str(d),name]
        rows.append([label if d==3 else '',d,*num(r,'best_worst_f_pct frozen_worst_f_pct best_worst_linear_pct')])
table('sets','lrrrr',['Evaluation set','Degree',r'Best $f_1$',r'$f_1$ at training scale','Best line'],rows,'8pt')
rows=[]
data=index(read(R/'matched_boosts.csv'),'degree box')
for d in DEG:
    orig,exp=[data[str(d),i] for i in ('original','expanded')]
    rows.append([d,*num(orig,'boosted_f_pct'),*num(exp,'boosted_f_pct boosted_linear_pct')])
table('expanded','rrrr',['Degree',r'Original $f_1$',r'Wider $f_1$',r'Wider linear'],rows,'10pt')

tex=(ROOT/'supplement_template.tex').read_text()
for name,val in tableout.items():
    mark='@@'+name+'@@'
    assert tex.count(mark)==1
    tex=tex.replace(mark,val)
assert '@@' not in tex
(ROOT.parent/'Numerical_Supplement.tex').write_text(tex)
