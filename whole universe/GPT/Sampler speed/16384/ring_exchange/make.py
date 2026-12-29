from cuts import *
for t in times[:2]:
    _,A,d,S,D=load(t);x=max(D,key=D.get)
    L=sorted(getcuts(A,d,S,x,84),key=lambda v:v[0]-v[1])
    out=''
    for f,l,I,H,F in L:
        if l-f<.10*D[x]:continue
        out+=f'{x} {f} {l}\n'
        for k in sorted(I):out+=' '.join(map(str,sorted(H[k])))+'\n'
        for p in sorted(map(sorted,F)):out+=' '.join(map(str,p))+'\n'
    save(home/str(t)/'cases.txt',out.encode())
    print(t,len(L),len(out.splitlines()))
