import os,re,glob,numpy as np
H=os.path.expanduser('~/mnt/');C={}
for d,hi in(('exchange5_O50k01',1200),('exchange5_O50k01R1',12750),('exchange5_Ofresh200k01',10**9)):
    for f in glob.glob(H+d+'/**/*.npz',recursive=True):
        m=re.findall(r'(\d{5,})',os.path.basename(os.path.dirname(f)));i=os.path.basename(f)[:-4]
        if m and i in '0123' and len(i)==1:
            e=int(m[-1])
            if 0<e<=hi:C.setdefault(int(i),{})[4*(e-250)]=f
def orders(f):
    z=np.load(f);c=np.bincount(z['p'][:,1:6].ravel(),minlength=len(z['v']));return dict(zip(z['v'][:,0].tolist(),c.tolist()))
nm={0:'fresh8171',1:'C40 start at r=5',2:'fresh3299',3:'C15 start at r=5'}
for i in sorted(C):
    t=sorted(C[i]);print(nm[i],'checkpoints',len(t),t[0],t[-1]);b0=[x for x in t if x>=(0 if i in(1,3) else 40000)][0]
    A=orders(C[i][b0]);u=sorted(A,key=A.get)[-30:];print('  base',b0,'biggest',A[u[-1]])
    for k in(20,40,80,100,120):
        w=[x for x in t if abs(x-b0-k*1000)<1500]
        if not w:continue
        B=orders(C[i][min(w,key=lambda x:abs(x-b0-k*1000))]);v=set(sorted(B,key=B.get)[-30:]);print('  after %dk: exist %.0f%%, in top 30 %.0f%%, connections kept %.0f%%'%(k,100*np.mean([x in B for x in u]),100*len(set(u)&v)/30,100*sum(B.get(x,0) for x in u)/sum(A[x] for x in u)))
