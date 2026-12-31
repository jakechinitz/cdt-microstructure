"""Two fully paired extensions retaining the earlier cells and their port order."""
from ranks import *
def node(faces,order,cols,C):
    s=np.stack([np.ones(7,dtype=np.int64),nodes],axis=1)
    args=[s[:,None,:],s[None,:,:]]+[cols[f] for f in faces]
    a,b,c,d=[args[i] for i in order]
    x,y=(det(a,b)*det(c,d))%P,(det(a,c)*det(b,d))%P
    return leaf(2,powers(x)*powers(y)[...,::-1]%P,C)@E%P
def transfer(t,larger,C):
    out=[]
    orig=[(0,1),(0,2),(1,2),(1,3),(2,3),(0,3)]
    if t==4:
        faces=orig+([(0,1),(2,3),(0,2),(1,3)] if larger else [])
        orders=[range(4)]*len(faces)
    if t==3:
        # A chain end is a leaf if no new path is present. Its unused matrix leg
        # gets contracted with the corresponding exterior spinor.
        faces=[(0,2),(1,2),(1,3),(2,3)]+([(1,2),(1,3),(2,3),(1,3)] if larger else [])
        orders=[[2,0,3,1]]+[[0,2,3,1]]*3+[range(4)]*4
    count=list(it.chain.from_iterable(faces))
    if t==3 and not larger:count+=[1,3]
    R=5 if larger else 3
    assert [count.count(i) for i in range(4)]==([1,R,R,R] if t==3 else [R]*4)
    for x in range(2,(7 if t==3 else 6*R+1)+2):
        cols=np.array([[0,1],[1,0],[1,1],[1,x]],np.int64)
        for i,f in enumerate(faces):
            M=node(f,orders[i],cols,C[i])
            Y=M if i==0 else (Y@M)%P
        if t==3 and not larger:
            # inverse metric cancels the last E and interpolation evaluates at x
            tail=inv(E)@L.T%P@powers(np.array(x))%P
            out.append(Y[:,0,:]@tail%P)
        else:out.append(np.trace(Y,axis1=1,axis2=2)%P)
    return np.array(out)
def compare(t,seed):
    m=4 if t==3 else 6
    C=columns(70,m+4,[(i,i+1) for i in range(0,m+4,2)],seed)
    old=transfer(t,False,C)
    full=transfer(t,True,C)
    C[m:]=C[m:,:1]
    fixed=transfer(t,True,C)
    return dict(seed=seed,old=rank(old),full=rank(full),fixed=rank(fixed),joint=rank(np.vstack((old,fixed))))
if __name__=='__main__':
    for t in (3,4):print(t,compare(t,13),compare(t,18371))
