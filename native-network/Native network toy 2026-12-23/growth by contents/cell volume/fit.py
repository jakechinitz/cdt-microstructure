# A) one flat-faced cell with four equal face areas A and closure: its largest shadow is at least 2/sqrt3 A = 1.1547 A. A region bounded by two faces of area A has shadow at most A.
import numpy as np
rng=np.random.default_rng(1);best=9
for _ in range(200000):
    # four unit vectors summing to zero: n1+n2=s, n3+n4=-s
    c=rng.uniform(0,2);s=np.array([0,0,c]);r=np.sqrt(max(0,1-c*c/4));a,b=rng.uniform(0,2*np.pi,2)
    p=np.array([r*np.cos(a),r*np.sin(a),0]);q=np.array([r*np.cos(b),r*np.sin(b),0]);n=np.array([s/2+p,s/2-p,-s/2+q,-s/2-q])
    m=max(np.linalg.norm(n[0]+n[k]) for k in (1,2,3));best=min(best,m)
print('least possible largest shadow over 200000 random shapes: %.4f A, exact bound %.4f A, room available 1.0000 A'%(best,2/np.sqrt(3)))
print('GPT internal face areas as share of a full face: %.3f to %.3f'%(0.2176/6**.5,0.8713/6**.5))
# B) locked pairs: five pairs at the least pair volume, against GPT's own bound for a flat region behind two full faces
print('five locked pairs need at least %.3f ordinary cells; flat room behind two full faces at most 1.093; GPT pocket has 0.35'%(5*1.63203/1.9023))
v=1.63203/2/1.9023;print('least share per locked cell %.3f; ten extra cells inside flat space of unchanged volume need at least %.1f old cells squeezed'%(v,10*v/(1-v)))
