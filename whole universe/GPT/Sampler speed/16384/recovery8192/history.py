"""Necessary conditions only, across the original saved frames. No evolution."""
from recover import old,one,frames,save,np,home,json
from itertools import combinations
from collections import Counter
def census(a):
 ids,ix=np.unique(a[:,:5],return_inverse=True)
 v=ix.reshape(-1,5);n=len(ids);orders=np.bincount(v.ravel())
 high=orders>=1024
 if not high.any():return []
 pos=np.zeros_like(v,bool);neg=np.zeros_like(v,bool)
 for j,(r,s) in enumerate(combinations(range(5),2)):
    z=a[:,j+5];pos[:,r]|=z>0;neg[:,r]|=z<0;pos[:,s]|=z<0;neg[:,s]|=z>0
 assert not (pos&neg).any()
 neutral=np.bincount(v[~(pos|neg)],minlength=n)
 out=[]
 for i in np.where(high)[0]:
    rows,col=np.where(v==i)
    tips=[len(set(v[rows][h[rows]])) for h in (neg,pos)]
    # For a merge started elsewhere INTO i, the opposite-side simplices
    # at i would have to become neutral after the merge. Check separately.
    out.append([int(ids[i]),int(orders[i]),int(neutral[i]),*tips])
 return out
def main():
 result=[]
 for path in sorted(old.glob("block_*.json")):
    r=json.loads(path.read_text())
    for sw,a in frames([old/r['dir']/('next_%07d.bin'%r['start'])]):
        result.append([sw,census(a)])
 assert [k for k,o in result]==list(range(200,100001,200))
 save(home/'original_high.json',json.dumps(result).encode())
 high=[s for k,o in result for s in o]
 print('frames, with high, high vertex instances, any neutral, sole time neighbour on either side',len(result),sum(bool(o) for k,o in result),len(high),sum(s[2]>0 for s in high),sum(1 in s[3:] for s in high))
 print('first',next((k for k,o in result if o),None),'last',result[-1])
if __name__=='__main__':main()
