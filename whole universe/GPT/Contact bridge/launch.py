from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv,subprocess,sys,time,math
old=Path('../Paired faces')
def run(name,p,sw,on,seed,level,target=1024,src='none'):
    if p<0 and src=='none':src=str(old/'pinch_0')
    cmd=['./bridge.exe',target,p,seed,-sw,6,10,name,1,src,1,on,.02,1,level]
    with open(name+'.csv','x') as f,open(name+'.times','x') as err:
        subprocess.run(list(map(str,cmd)),stdout=f,stderr=err,check=True)
    print(name,Path(name+'.times').read_text().splitlines()[-2:],flush=True)
def events(name,on,tg=1024):
    logs=list(csv.DictReader(open(name+'.events')))
    for e in logs:
        j,k=int(e['M']),int(e['Mnew']);dm=k-j
        dn=1 if int(e['split']) else -1
        z=dn*on*math.log(4.)-.8*dm-.02*((k-tg)**2-(j-tg)**2)
        q=int(e['dxnew'])/k/(int(e['dx'])/j)
        assert math.isclose(math.exp(z)*q,float(e['ratio']),rel_tol=1e-10)
    return logs
def test():
    def get(p):
        from itertools import combinations as C
        d={};K=set()
        for r in Path(str(p)+'.txt').read_text().splitlines():
            a=list(map(int,r.split()));v=a[:5];K.add(tuple(sorted(v)))
            for (i,j),s in zip(C(v,2),a[5:]):
                e=tuple(sorted((i,j)));l=s if i<j else -s
                assert d.setdefault(e,l)==l
        return K,d
    run('pair',-1,10,1,1301,-1,200,str(old/'witness0_0'))
    assert get('pair_0')==get('pair_2')==get(old/'witness0_0')
    assert get('pair_1')==get(old/'witness1_0')
    run('short',0,10,1,1301,-2,200)
    run('baseline',0,60,1,987791,0)
    for suffix in ['.csv','.bin','.geom']:
        assert Path('baseline'+suffix).read_bytes()==(old/('gate1'+suffix)).read_bytes()
    print('regression ok',flush=True)
def parallel(cmds):
    with ThreadPoolExecutor(3) as ex:list(ex.map(lambda c:run(*c),cmds))
if __name__=='__main__':
    if 'test' in sys.argv:test()
    if 'audit' in sys.argv:
        parallel([('audit'+str(j),-1,140,1,10107+j,-3,200,str(old/('witness'+str(j)+'_0'))) for j in range(2)])
        for j in range(2):events('audit'+str(j),1,200)
    if 'screen' in sys.argv:
        parallel([('s_'+s+'_'+a,p,6000,on,rng,2) for on,a in [(1,'on'),(0,'off')] for s,p,rng in [('thin',0,987791),('spread',5,988782),('joined',-1,1917289)]])
