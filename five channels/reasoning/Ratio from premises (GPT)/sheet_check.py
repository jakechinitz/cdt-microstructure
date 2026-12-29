from pathlib import Path
from itertools import combinations
import sys,os,json,inspect,csv
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'Sampler speed'/'16384'))
from cutoff_report import one,frames,score,stat,np,fw,save,prev
# Use the production reader's signs and retain its intermediate sheet-incidence matrix.
src=inspect.getsource(one).replace('def one(', 'def inspect_one(')
assert 'return m,f,deg.max()/n' in src
src=src.replace('return m,f,deg.max()/n', '''
    assert np.all((h[y]-h[x]-w)%D==0)
    assert np.all(cnt.sum(1)>0) and np.all(cnt.sum(0)%4==0)
    types=np.sort(np.stack([(np.max(g,axis=2)>0).sum(1),(np.min(g,axis=2)<0).sum(1)],axis=1),axis=1)
    t=10*types[:,0]+types[:,1]
    assert set(t)<={12,13,14,22,23}
    spatial=cnt.sum(0)//4
    assert 2*sum(spatial)==np.count_nonzero(t<20)
    L=np.bincount(h,weights=np.sqrt(np.where(t==14,11,np.where(t==22,27,19))),minlength=D)
    # the spatial walls in sheet j must separate intervals j and j+1
    group=(cnt>0).sum(1)
    assert m.max()==deg.max()
    ambiguous=group>1
    tied=(cnt==cnt.max(1)[:,None]).sum(1)>1
    any_peak=((deg[:,None]==m[None,:])&(home[:,None]==np.arange(D)[None,:]))
    n_amb=(any_peak&ambiguous[:,None]).any(0).sum()
    n_ties=(any_peak&tied[:,None]).any(0).sum()
    frac=(cnt*deg[:,None]/cnt.sum(1)[:,None]).max(0)
    cell=cnt.max(0)
    return [m,frac,cell], [V,L,spatial], [len(u),sum(ambiguous),sum(tied),n_amb,n_ties,any(ambiguous[deg==deg.max()]),np.mean(np.isin(t,[12,13,22]))]
''')
exec(src)
def go(start):
 base=prev/'production'/(start+'10')
 rows=[];profiles=[]
 for p in sorted(base.glob('block_*.json')):
    r=json.loads(p.read_text())
    if r['completed']<=66666:continue
    for sw,a in frames([base/r['dir']/('next_%07d.bin'%r['start'])]):
        i=sw-r['end']+r['completed']
        if i<=66666:continue
        m,V,c=inspect_one(a)
        if not rows or i==100000:assert np.array_equal(one(a,10)[0],m[0])
        rows.append([i,*c,*[v for z in m for v in score(z)]])
        profiles.append(V)
 R=np.array(rows,float)
 assert len(R)>160 and np.isfinite(R).all()
 profiles=np.array(profiles)
 W=np.stack([fw(profiles[:,i,:]) for i in range(3)],axis=1)
 print(start,len(R),'ambiguous/ties among points',R[:,2:4].sum(0)/R[:,1].sum(),'peak instances',R[:,4:6].sum(0),'global',sum(R[:,6]),'nonlayer',R[:,7].mean())
 print('widths raw continued spatial',W.mean(0))
 for i in (8,12,16):
    print('T,amp,rank,negative share',R[:,i:i+4].mean(0),'stats',stat(R[:,i]))
 print('endpoint',R[-1])
 header='sweep,n,ambiguous,tied,ambiguous_max,tied_max,global_ambiguous,nonlayer_fraction,'+','.join(a+'_'+b for a in ('original','split','cell') for b in ('T','amplitude','rank','negative'))+',raw_width,continued_width,spatial_width'
 save(home/(start+'_sheets.csv'),(header+'\n'+''.join(','.join(str(v) for v in row)+'\n' for row in np.column_stack((R,W)))).encode())
if __name__=='__main__':
 for s in ['even','hump']:go(s)
