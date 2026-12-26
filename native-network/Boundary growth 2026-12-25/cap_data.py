import numpy as np
from pathlib import Path
def groups():
    for folder in ['caps','half','twice','caps_E']:
        for p in sorted(Path(folder).glob('c*_*_0.npz')):
            s,L,_=p.stem.split('_')
            yield folder,int(s[1:]),int(L)
def read(folder,s,L,num=10):
    for i in range(3):
        d=np.load(Path(folder)/f'c{s}_{L}_{i}.npz')
        X=d['m'];T=d['tr']
        for j in np.arange(num)*(len(X)//num)+len(X)//(2*num):
            yield X[j,:int(T[j,0])].astype(np.int32)
def paths(s):
    return [x for f,seed,L in groups() if seed==s for x in read(f,s,L)]
if __name__=='__main__':
    from time_probe import tables
    for seed in range(4):
        h=paths(seed)
        print(seed,len(h),flush=True)
        tables(seed,h,'cap_forms')
