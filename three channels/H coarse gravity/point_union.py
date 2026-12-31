import dual as d
from dual import np,Path,json,hashlib
root=Path('C:/cdt_phase_test')
folders={'16':'ordinary3_Fresh16k01/measurement','32':'ordinary3_Grown32k01/settle','final':'ordinary3_Grown32k01/measurement'}
def new(size,t,j):
    home=root/folders[size]/('block_%08d'%t)
    rec=json.loads((home/'verified.json').read_bytes())
    it=rec['items'][j]; f=home/it['file']
    assert rec['epoch']==t and hashlib.sha256(f.read_bytes()).hexdigest()==it['sha256']
    with np.load(f) as a:
        return a['v'],a['p'][:,1:6].astype(np.int32),it['state']
def old(f,r):
    buf=d.gzip.open(f,'rb').read()
    assert hashlib.sha256(buf).hexdigest()==r['state_sha256']
    def parse(tag,k):
        x=buf.index(b'{',buf.index(tag)); y=buf.index(b'}',x)+1
        return d.numbers(np.frombuffer(buf,'u1'),x,y,k)
    a=parse(b'"vtime"',2*r['N0']).reshape(-1,2)
    p=parse(b'"pent"',6*r['N4']).reshape(-1,6)
    return a,d.remap(a[:,0],p[:,1:]),r
@d.njit
def hits(v,mask,layers,nv,k):
    # Remaining probability of missing each independent layer, conditioned on its previous misses.
    hist=np.zeros(6,np.int64);rand=0.
    for i in range(len(v)):
        h=0;miss=1.
        for j in range(5):
            x=v[i,j];h+=mask[x]
            if miss>0:
                t=layers[x];left=nv[t]
                for q in range(j):
                    if layers[v[i,q]]==t:left-=1
                miss*=1-k/left
        hist[h]+=1;rand+=1-miss
    return hist,rand/len(v)
def measure(a,v,r):
    ids,layers=a.T;nv=np.bincount(layers)
    assert len(v)==r['N4'] and v.min()>=0 and v.max()<len(a) and nv.tolist()==r['nv'] and nv.min()>=3
    deg=np.bincount(v.ravel());ix=np.lexsort((ids,-deg,layers));base=np.cumsum(nv)-nv
    assert deg[ix[base]].tolist()==r['O'] and len(deg)==len(a)
    ans={}
    for k in (1,3):
        chosen=ix[(base[:,None]+np.arange(k)).ravel()]
        mask=np.zeros(len(a),np.int32);mask[chosen]=1
        h,rand=hits(v,mask,layers,nv,k)
        s=int(deg[chosen].sum())
        assert s==h@np.arange(6) and sum(h)==len(v)
        ans[str(k)]=dict(incidence=s/len(v),union=1-h[0]/len(v),random=rand,selected=len(chosen)/len(a),hist=h.tolist())
    return ans
def archive():
    for name in ('M64','R64','H1','H2','H3','H4'):
        home=d.base/name
        rows=list(map(json.loads,open(home/'op2_log.jsonl')))
        end=rows[-1]['sweep'];start=end-(200000 if name.startswith('H') else 150000)
        frames=[x for x in rows if x['sweep']>start]
        top=np.mean([sum(x['O'])/x['N4'] for x in frames])
        for r in frames:
            f=home/'snapshots'/('state_%d.json.gz'%r['sweep'])
            if f.exists():yield name,r['sweep'],top,old(f,r)
def pair(size):
    for j in range(2):
        for t in range(101000,200001,1000):
            yield size+'k-'+str(j+1),t,None,new(size,t,j)
if __name__=='__main__':
    import sys
    task=sys.argv[1]
    iterator=archive() if task=='archive' else pair(task)
    with open('coverage_'+task+'.jsonl','x') as out:
        for name,t,top,data in iterator:
            row=dict(name=name,t=t,all_log_top=top,**measure(*data))
            print(json.dumps(row),file=out,flush=True)
            if t%100000==0 or task=='archive':print(name,t,round(row['3']['union'],4),flush=True)
