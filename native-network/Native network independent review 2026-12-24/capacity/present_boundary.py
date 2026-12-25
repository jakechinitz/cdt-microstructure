"""Follow-up tests for bypass of 30 cells and the truncation of openings."""
from present_sim import *
def probe(which):
    H,S,E,n,w,I=model('outer','shared')
    M=len(S)
    if which=='no30':
        keep=np.ones(len(E));keep[:M][S==30]=0
        H=sp.diags(keep)@H@sp.diags(keep)
    if which=='split':
        # Duplicate only those openings that both finish and start a join at 30.
        # Each copy connects back to the same complete 30. No other change.
        both={q for u,v,p,q,c in D['joins'] if sz[v]==30}
        changes=[]
        for u,v,p,q,c in D['joins']:
            if p not in both:continue
            old=I[p];hub=H.getrow(old)
            next_nodes=[t for t in hub.indices if E[t]==60 and t>=M]
            assert len(next_nodes)==1 and H[old,u]>0
            changes.append((old,u,next_nodes[0]))
        print('split',len(changes),flush=True)
        G=sp.block_diag([H,sp.csr_matrix((len(changes),len(changes)))]).tolil()
        for i,(z,u,t) in enumerate(changes,len(E)):
            G[i,u]=G[u,i]=H[z,u]
            G[i,t]=G[t,i]=H[z,t]
            G[z,t]=G[t,z]=0
        H=G.tocsr();E=np.r_[E,np.full(len(changes),59)]
    if which=='all_cuts':
        # Boundary control. Add the missing norm of one reversible opening
        # per existing bond. Unlisted states can only return to their parent.
        L=np.rint(2*S-H[:M].power(2).sum(1).A1)
        idx=np.flatnonzero(L>0)
        print('missing',L.min(),L.max(),len(idx),flush=True)
        A=sp.csr_matrix((np.sqrt(L[idx]),(idx,np.arange(len(idx)))),shape=(len(E),len(idx)))
        H=sp.bmat([[H,A],[A.T,None]],format='csr')
        E=np.r_[E,2*S[idx]-1]
        assert abs(H[:M].power(2).sum(1).A1-2*S).max()<1e-9
    return H,S,E
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--output',required=True)
    with open(a.parse_args().output,'x',newline='') as f:
        w=csv.writer(f);w.writerow('test sample same rearranged up30 up40 down10 unfinished bonds closed_N norm_err diff'.split())
        for t in ('all_cuts','no30','split'):
            H,S,E=probe(t);P,err=propagation(H,S,E,1024)
            for label,k in [('early',P[:513]),('late',P[512:])]:
                v=simpson(k,axis=0)/512
                diff=abs(v-simpson(k[::2],axis=0)/256).max()
                print(t,label,np.round(scores(v),9),err,diff,flush=True)
                w.writerow([t,label,*scores(v),err,diff]);f.flush()
