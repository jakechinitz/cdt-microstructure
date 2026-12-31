"""Exact algebraic benchmarks for a 6-field precision fit. No Monte Carlo."""
from wind import *
def fit(C,n):
    # C: shape (K,6,K,6), a known ensemble covariance in a common reference frame
    K=len(C)
    assert K>=8 and C.shape==(K,6,K,6)
    m=np.arange(1,4)
    z=np.exp(-2j*np.pi*np.outer(m,np.arange(K))/K)/np.sqrt(K)
    F=np.einsum('mi,iajb,mj->mab',z,C,z.conj()).real
    assert np.linalg.eigvalsh(F).min()>0
    P=np.linalg.inv(F)
    x=4*np.sin(np.pi*m/K)**2
    def slope(c):
        a=x[:c]-x[:c].mean()
        return np.einsum('i,ijk->jk',a,P[:c])/(a@a)/(2*n)
    H=np.linalg.inv(C.reshape(6*K,6*K)).reshape(K,6,K,6)
    def block(lag):
        return np.mean([H[i,:,(i+lag)%K,:] for i in range(K)],axis=0)
    # In this model only the global spring contributes at distance three.
    direct=(block(3)-block(1))/(2*n)
    def diagnostic(S):
        V=S[0,0];G=np.linalg.eigvalsh(S[1:,1:])
        return dict(R=(8/3)*G.mean()/V,spread=max(abs(G/G.mean()-1)),mix=np.linalg.norm(S[0,1:])/np.sqrt(V*G.mean()),
                    volume=V,shapes=G)
    return diagnostic(slope(3)),diagnostic(slope(2)),diagnostic(direct),slope(3)
def control(K,truth=1,challenge='base'):
    n=32000/K
    L=2*np.eye(K)-np.roll(np.eye(K),1,0)-np.roll(np.eye(K),-1,0)
    V=.02;S=np.diag([V]+[V*3*truth/8]*5)
    S[0,1]=S[1,0]=.1*np.sqrt(S[0,0]*S[1,1])
    if challenge=='anisotropy':
        S[3,3]*=.5;S[5,5]*=1.5
    if challenge=='mixing':S[0,1]=S[1,0]=.45*np.sqrt(S[0,0]*S[1,1])
    pot=np.diag(np.arange(1.,7.))+.2*np.ones((6,6))
    H=np.kron(np.eye(K),pot)+2*n*np.kron(L,S)
    H[::6,::6]+=2*.001*n*n
    if challenge=='fourth':
        H+=2*n*np.kron(L@L,np.diag([0.]+[4*S[1,1]]*5))
    C=np.linalg.inv(H)
    if challenge=='normalization':
        d=np.tile([1.,1.,1.]+[2**-.5]*3,K)
        C=C*d[None,:]*d[:,None]
    one,two,direct,out=fit(C.reshape(K,6,K,6),n)
    err=np.linalg.norm(S-out)/np.linalg.norm(S)
    mismatch=max(abs(one['R']/r['R']-1) for r in [two,direct])
    passes=(.8<=one['R']<=1.25 and one['spread']<=.25 and one['mix']<=.20 and mismatch<=.15)
    assert passes==(truth==1 and challenge=='base')
    if challenge not in ('normalization','fourth'):
        assert err<1e-8 and abs(one['R']-truth)<1e-8
    if challenge=='fourth':assert mismatch>.15
    return dict(K=K,truth=truth,test=challenge,primary=one,two=two,direct=direct,err=err,disagreement=mismatch,consistent=bool(passes))
def main():
    cases=[control(k,r) for k in [16,24,40] for r in [.5,1.,2.]]
    cases.extend(control(k,1,name) for k in [16,24,40] for name in ['anisotropy','mixing','normalization','fourth'])
    for r in cases:
        print(r['K'],r['test'],r['truth'],round(r['primary']['R'],5),round(r['disagreement'],4),r['consistent'])
    save('precision.json',cases)
if __name__=='__main__':
    job=guard.limit();main()
