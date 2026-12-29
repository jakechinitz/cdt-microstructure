from check_star import *
def decoded(stem,tag):
    return [r for r in csv.reader(Path(stem+'.csv').read_text().replace('\\nM,','\nM,').splitlines()) if r[0]==tag]
def metrics(stem):
    p=decoded(stem,'P');h=decoded(stem,'M');assert len(p)==len(h)==32
    b=amp(surface(stem+'_0'));c=list(map(int,p[-1][2:]))
    assert any(np.array_equal(c,np.roll(surface(stem+'_32'),i)) for i in range(10))
    return np.array([[float(r[4]),(float(r[6])-float(r[5]))**2,float(r[7]),(amp(list(map(int,q[2:])))-b)**2] for r,q in zip(h,p)])
if __name__=='__main__':
    s=[]
    for n in names:
        a=np.array([metrics(n+'_'+z).sum(axis=0) for z in ['shortBase','shortP']])
        s.append(a)
    for a in s+[np.sum(s,axis=0)]:
        z=a[:,1:]/a[:,:1];print(a[:,0],z[1]/z[0])
