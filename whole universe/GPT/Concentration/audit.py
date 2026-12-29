from diagnose import *
import sys,subprocess
sys.path.insert(0,str(base))
from independent import verify2
from itertools import permutations
def check():
    # For any triangle and two distinct boundary tetrahedra incident on it,
    # count marked paths from either simplex across that wall, in both orders.
    for m in (4,5,9,17):
        ring=[(0,1,2,3+i,3+(i+1)%m) for i in range(m)]
        count=Counter(q[3] for t in ring for q in permutations(t) if set(q[:3])=={0,1,2})
        for a,b in C(range(3,3+m),2):
            assert count[a]==count[b]==12
            assert sum(a in p[3:] for p in ring)==sum(b in p[3:] for p in ring)==2
            assert (count[a]*2+count[b]*2)==48
    print('path counts pass')
    with open('probes.csv','x') as out:
        print('tag,tries,successful,max_moved,saved,short,long',file=out)
        for stem in paths(32000,0):
            for m in [16000,32000]:
                root=str(stem)+f'_{m}';tag='p'+Path(root).stem
                K,ct,P,L,neck=scan(Path(root+'.txt'))
                with open(tag+'.list','x') as f:
                    for face in neck:
                        if not any(L[e] for e in C(face,2)):print(*face,file=f)
                s=subprocess.check_output(['./test.exe',root,tag+'.list',tag],text=True).strip()
                print(s,flush=True);print(s,file=out,flush=True)
                saved=int(s.split(',')[4])
                for i in range(1,saved+1):
                    dst=tag+'_'+str(i)
                    assert verify2(dst)==len(K)
                    Q,qc,_,_,_=scan(Path(dst+'.txt'))
                    assert set(qc)==set(ct)
                    assert sorted(np.loadtxt(dst+'.txt')[:,5:].astype(int).astype(bool).sum(1))==sorted(np.loadtxt(root+'.txt')[:,5:].astype(int).astype(bool).sum(1))
if __name__=='__main__':check()
