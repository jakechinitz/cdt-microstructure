"""Reproduce the integrated screen in a fresh sibling output directory.
Default runs the short checks only. Pass --screen for all tests.
"""
from pathlib import Path
import os,sys,subprocess,argparse,datetime,shutil
here=Path(__file__).resolve().parent
stamp=datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f')
def script(name,where):
    print('Running',name,flush=True)
    subprocess.run([sys.executable,'-B',str(here/name)],cwd=where,check=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--screen',action='store_true',help='Run integration and diagnostic controls')
    args=p.parse_args()
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    script('mesh.py',here)
    from dynamics import exact,evolve
    from numpy import isclose
    o=exact(6,.85,72)
    assert isclose(o[0,0],14,atol=.1)
    rows,_=evolve(6,.85,6,72,True,True)
    assert rows[-1][-1]<1e-6
    print('Short checks passed',flush=True)
    if not args.screen:return
    folder=here/('screen_'+stamp);folder.mkdir()
    print(folder,flush=True)
    script('dynamics.py',folder)
    dst=folder/'checked';dst.mkdir()
    for f in folder.glob('p*.npy'):shutil.copyfile(f,dst/f.name)
    script('compare.py',dst)
    for name in ['review.py','pairmesh.py','moments.py','rank.py','panel.py','restart.py','evaluate.py']:
        script(name,folder)
    print('Finished the screen. Check verdict.json before using the approximation.')
if __name__=='__main__':main()
