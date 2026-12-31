"""Rebuild the Paper I analysis, optionally replaying every graph first."""
from pathlib import Path
import os, subprocess, sys, argparse
base=Path(__file__).resolve().parent

def main():
    if not __debug__: raise SystemExit('Use Python without -O.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--replay',action='store_true',help='Regenerate the graphs and all controls before analysis.')
    p.add_argument('--jobs',type=int,default=2)
    a=p.parse_args()
    if a.jobs<1:p.error('At least one worker is required.')
    os.chdir(base)
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',
                      PYTHONDONTWRITEBYTECODE='1',MPLBACKEND='Agg')
    def run(*args):
        print('Running',*args,flush=True)
        subprocess.run([sys.executable,*args],check=True)
    if a.replay:
        import numpy as np
        saved={name:np.load(base/'results'/(name+'.npy'),allow_pickle=False)
               for name in ('grid9000','new9000')}
        run('window.py','--jobs',str(a.jobs))
        run('audit.py')
        run('control.py','--jobs',str(a.jobs))
        for name,old in saved.items():
            cur=np.load(base/'results'/(name+'.npy'),allow_pickle=False)
            np.testing.assert_allclose(cur,old,rtol=0,atol=1e-10)
            print(name,'max absolute control array discrepancy',np.abs(cur-old).max(),flush=True)
    for script in ['verify','identity','arc','diagnostics','check_formula','region','law_scores','ratio',
                   'window_scores','crosscheck','figure','scores','verify_controls','profile_plot']:
        run(script+'.py')
    run('check_rescaling.py','--lp')
    run('supplement.py')
    run('check_manuscript.py')
if __name__=='__main__':main()
