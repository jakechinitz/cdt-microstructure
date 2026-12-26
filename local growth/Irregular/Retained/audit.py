"""Check connectivity, range of the control traffic and a stability ceiling."""
from retained import *
from geometry import coeff
def check():
    distance=[]
    for mask in range(64):
        graph=blocks(mask).toarray()
        # An A0 and three outer B terminals hear the external flags.
        flags=np.zeros(54,np.int32)
        flags[0]=42
        for k,a in enumerate([18,6,2]):flags[27+a]=1<<(2*k)
        u=0
        while flags.min()!=63:
            flags=np.bitwise_or.reduce(flags[None,:]*graph.astype(int),axis=1)|flags
            u+=1
            assert u<=13
        distance.append(u)
    assert pipeline(63)==53
    # Upper bound over all choices of neighbours of one block. Coarse
    # nodes have one fixed internal edge, at most three external links.
    p=np.exp(coeff())
    ceiling=1+3*max(p)
    for mask in range(64):
        a=6-mask.bit_count()
        M=blocks(mask).toarray()
        # within-block edges are distinguished by port on B
        s=np.zeros(54)
        items=common.copy()
        for k in range(6):
            if not mask>>k&1:items+=caps[k//2][k%2]
        for b,k,j in items:
            val=(p[a+6*(k!=0)] if a else 1.)/3
            s[27+b]+=val;s[j]+=val
        for i,(port,plus,minus) in enumerate(cross):
            for k,(send,recv) in enumerate([([port]+plus,minus),(minus,[port]+plus)]):
                if mask>>(2*i+k)&1:
                    def bound(d):
                        return max([p[24+a+b+10*(d!=0)] if a+b else 1. for b in range(6)])/3
                    for b,d,j in send:s[27+b]+=bound(d)
                    for b,d,j in recv:s[j]+=bound(d)
                elif k==0:s[27+port[0]]+=p[18+a]
                else:s[0]+=p[12+a]
        ceiling=max(ceiling,27*s.max())
    levels=json.loads((home/'gravity_20261226_120159_986117'/'metric.json').read_text())['scales']
    ticks=[0,35,53,75,103,105]
    cfl=[int(np.ceil((b-a)/100*45/L*np.sqrt(8*(ceiling if a else 4))/(1.96*levels[a]))) for a,b in zip(ticks,ticks[1:])]
    assert all(x>=y for x,y in zip([100,190,194,199,17],cfl)),cfl
    budget=dict(notify=2,walk=28,root_exchange=2,broadcast=22,descriptor=1,relax=28,finish=1)
    assert sum(budget.values())*4+705<=1050
    return dict(flood=distance,max_rate=ceiling,cfl=cfl,split=budget,total=sum(budget.values())*4+705)
if __name__=='__main__':
    d=check();print(d);save(outdir('account')/'check.json',d)
