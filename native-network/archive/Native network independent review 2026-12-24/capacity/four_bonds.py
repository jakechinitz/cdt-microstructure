"""Exploratory follow-up. Independent propagation, including all unfinished states."""
from four_way import *
def run(graph,rule,steps):
    H,size,c=model('root' if rule=='equal_choice' else rule,graph)
    K,_,_=model('per_link_0.5',graph)
    excess=K.diagonal()*2
    del K
    assert np.all(excess[:len(size)]==2*size-40)
    if rule=='equal_choice':
        # Junction has odd -21, -1 or 19 excess, qualified by topology:
        # the first node per size route, exactly one incident complete small web.
        Q=H.tocoo()
        end=np.minimum(Q.row,Q.col)
        m=(end<len(size)) & (np.abs(Q.data-1/np.sqrt(2))<1e-12)
        j=np.unique(np.maximum(Q.row[m],Q.col[m]))
        assert len(j)==sum(1 for u,v,n,h,_,_ in G if v<len(size) and h>n)
        Q.data[m]*=np.sqrt(11)
        Q.data[(np.isin(Q.row,j)|np.isin(Q.col,j))&~m]*=np.sqrt(11/21)
        H=Q.tocsr()
        assert abs(H-H.T).max()==0
    A=sp.diags(np.where(excess%2,1.,-1.))@H
    assert abs(A+A.T).max()==0
    del H
    v=np.zeros(len(excess));v[1]=1.
    rows=[]
    for offset in range(0,steps,16):
        Y=expm_multiply(A,v,start=0,stop=4*pi*16/steps,num=17,traceA=0)
        v=Y[-1].copy()
        Y*=Y
        assert abs(Y.sum(1)-1).max()<1e-10
        Z=Y[:,:len(size)]
        rows.extend(np.column_stack((Y@excess,Z.sum(1),Z[:,size>20].sum(1),Z[:,0],Z@excess[:len(size)]/2))[0:17 if offset+16==steps else 16])
    return np.array(rows)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',required=True)
    with open(parser.parse_args().output,'x',newline='') as f:
        w=csv.writer(f)
        w.writerow(['rule','graph','gt','all_excess_bonds','complete','up','down','raw_closed_cell_excess'])
        for g,r in [('core','root'),('match20','root'),('core','equal_choice'),('core','one_budget'),('marked','root'),('outer','root')]:
            steps=2048 if g=='marked' else 1024
            Z=run(g,r,steps)
            w.writerows([r,g,x,*row] for x,row in zip(np.linspace(0,4*pi,steps+1),Z))
            f.flush()
            for Y in [Z[:steps//2+1],Z[steps//2:]]:
                z=simpson(Y,axis=0)*2/steps
                print(g,r,'excess bonds, closed, up, down, raw excess cells',z,'conditional',z[-1]/z[1],'grid error',abs(z-simpson(Y[::2],axis=0)*4/steps).max(),flush=True)
