import gzip,json,os,sys,numpy as np,re,gc,time
R=os.path.expanduser('~/mnt/large_volume_2026-12-08/runs/')
def orders(f):
    s=gzip.open(f,'rt').read();i=s.index('"pent"');j=s.index('"nbr"');b=s[i+6:j];del s
    b=re.sub(r'"\d+": ?\[','[',b);a=np.array(re.findall(r'\d+',b),dtype=np.int64);u,c=np.unique(a,return_counts=True);return dict(zip(u.tolist(),c.tolist()))
t0=time.time()
for run,ks in(('C40',(20,40,80,120,160,200)),('H3',(40,80,160,200,400,570))):
    names=sorted(os.listdir(R+run+'/snapshots'),key=lambda n:int(re.findall(r'\d+',n)[0]));S={int(re.findall(r'\d+',n)[0]):n for n in names};b=min(S);A=orders(R+run+'/snapshots/'+S[b]);u=sorted(A,key=A.get)[-30:];print(run,'from',b,'to',max(S),'biggest',A[u[-1]],flush=True)
    for k in ks:
        n=b+k*1000
        if n not in S:continue
        if time.time()-t0>140:break
        B=orders(R+run+'/snapshots/'+S[n]);v=set(sorted(B,key=B.get)[-30:]);print('  after %dk: exist %.0f%%, in top 30 %.0f%%, connections kept %.0f%%'%(k,100*np.mean([x in B for x in u]),100*len(set(u)&v)/30,100*sum(B.get(x,0) for x in u)/sum(A[x] for x in u)),flush=True);del B;gc.collect()
