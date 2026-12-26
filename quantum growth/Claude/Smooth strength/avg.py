import re,collections,numpy as np
D=collections.defaultdict(list)
for f in ('r12.txt','r3.txt','r4.txt'):
    for l in open(f):
        m=re.match(r'L=(\d) d=([\d.]+)',l)
        if not m or 'total' not in l: print('bad',l[:80]);continue
        v=re.findall(r'wt ([\d.]+) ([\d.]+)/([\d.]+)',l);D[m[1],m[2]].append([(float(a),float(b),float(c)) for a,b,c in v]);t=re.search(r'total-1 (\S+) top (\S+)',l)
        if abs(float(t[1]))>1e-6 or float(t[2])>3e-3: print('check',l[-60:].strip())
for k in sorted(D,key=lambda k:(k[1],k[0])):
    a=np.array(D[k]);print('d',k[1],'lines',k[0],'draws',len(a),' '.join('wt%.1f %.2f(±%.2f)'%(a[0,j,0],a[:,j,1].mean()/a[0,j,2],a[:,j,1].std()/a[0,j,2]) for j in range(1,a.shape[1])),'| units per line at end %.1f'%a[:,-1,1].mean())
