from edge import *
# Independently recompute full angle and volume differences on the whole
# affected neighborhood, retaining all ten angle terms for every simplex.
def full(g,x):
    n=len(g['link']);A=0;V=0
    for k in g['link']:A+=2*pi*sqrt(x*(4*q(k)-x))/4
    for h,count in g['pat']:
        Q=np.array([[q(abs(i-j)) for j in h] for i in h])
        Q[0,4]=Q[4,0]=x
        # origin is the middle vertex
        Q=Q[np.ix_([2,0,1,3,4],[2,0,1,3,4])]
        G=(Q[0,1:]+Q[1:,0,None]-Q[1:,1:])/2
        R=np.linalg.cholesky(G)
        V+=count*np.linalg.det(R)/24
        coords=np.vstack([np.zeros(4),R])
        norms=np.linalg.inv(np.column_stack([np.ones(5),coords]))[1:].T
        norms/=np.linalg.norm(norms,axis=1)[:,None]
        for i,j in combinations(range(5),2):
            a,b,c=coords[[k for k in range(5) if k not in (i,j)]]
            D=np.stack((b-a,c-a))
            area=sqrt(np.linalg.det(D@D.T))/2
            A-=count*area*acos(-norms[i]@norms[j])
    return np.array([A,V])
if __name__=='__main__':
    errors=[]
    for j in [23,24]:
        g=read('overlap')[j]
        for x in [.1,.75,4/3,2.5]:
            d=1e-4
            observed=(full(g,x-2*d)-8*full(g,x-d)+8*full(g,x+d)-full(g,x+2*d))/(12*d)
            want=evaluate_edge(g,x)
            errors.append(np.max(abs(observed-want)))
    print('maximum absolute discrepancy',max(errors))
    assert max(errors)<1e-7
