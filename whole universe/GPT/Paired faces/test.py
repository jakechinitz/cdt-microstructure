import sys,csv,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations as C
sys.path[:0]=['../Fragmentation','../Block size screen','../Capacity incidence']
from analyze import verify
from incidence import inspect
from test_rule import check
def pinch():
    # 11 levels, glue v_0 to v_1 at vertex 0 only. Give the seam a unit winding.
    stem='pinch_0'
    rows=[];winds=[]
    for t in range(11):
        for tet in C(range(5),4):
            for i in range(4):
                a=[5*t+k for k in tet[:i+1]]+[5*((t+1)%11)+k for k in tet[i:]]
                z=[int(t==10 and v<5) for v in a]
                q=[0 if v==5 else v for v in a]
                if len(set(q))<5:continue
                s=[int(j<=i<k and not(t==0 and (q[j]==0 or q[k]==0))) for j,k in C(range(5),2)]
                rows.append(q+s);winds.append(z[1:])
    def emit(name,lines):
        with open(name,'x') as f:
            for row in lines:print(*row,file=f)
    emit(stem+'.txt',rows);emit(stem+'.wind',winds)
    from collections import Counter
    d=Counter(i for r in rows for i in r[:5])
    with open('pinch.csv','x') as f:
        print('sweep,N4,N0,peak',file=f);print(0,len(rows),len(d),max(d.values()),sep=',',file=f)
    print(verify(stem))
    p=Path(stem+'.txt');m=inspect(p)
    assert m['many']==m['one']==m['unused']==0 and m['K13']+m['K22']>0
    print(m);check(p)
def run(name,p,on,sw,veto=1,seed=None):
    if seed is None:seed=862110+991*p+125681
    cmd=['./paired.exe',1024,p*5 if p>=0 else -1,seed,-sw,6,10,name,1,'pinch_0' if p<0 else 'none',1,on,.02,veto]
    with open(name+'.csv','x') as f,open(name+'.times','x') as err:
        subprocess.run(list(map(str,cmd)),stdout=f,stderr=err,check=True)
    print(name,Path(name+'.times').read_text().splitlines()[-1],flush=True)
def test():
    pinch()
    for v in [0,1]:
        name='gate'+str(v)
        run(name,0,1,60,v)
        if v==0:
            for ext in ['.csv','.geom','.bin']:
                blob=Path(name+ext).read_bytes()
                assert (Path('../Counting control')/('r1_thin_on'+ext)).read_bytes().startswith(blob)
        else:
            assert int(Path(name+'.times').read_text().splitlines()[-1].split(',')[6])>0
            verify(name+'_60')
            check(Path(name+'_60.txt'))
    print('verified',flush=True)
names=[('paired_'+k+'_'+j,i,on) for i,k in enumerate(['thin','spread']) for on,j in enumerate(['off','on'])]
if __name__=='__main__':
    if 'test' in sys.argv:test()
    if 'screen' in sys.argv:
        with ThreadPoolExecutor(4) as ex:list(ex.map(lambda a:run(*a,6000),names))
    if 'pinched' in sys.argv:
        with ThreadPoolExecutor(2) as ex:list(ex.map(lambda on:run('joined_'+['off','on'][on],-1,on,6000,1,1917289),range(2)))
