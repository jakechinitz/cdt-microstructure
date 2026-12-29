import re,cmath,math,sys
for f in sys.argv[1:]:
    L=[l for l in open(f) if l.startswith('sweep') and l.count('.')>20][1:];g=lambda k,l:float(re.search(k+r' ([\d.]+)',l).group(1))
    N=[g('N0',l) for l in L];b=[g('busiest',l) for l in L];r=[g('max/min',l) for l in L];h=len(L)//2;m=lambda a:sum(a)/len(a)
    W=[]
    for l in L[h:]:
        v=list(map(float,l.split('V:')[1].split()))[:20]
        if len(v)<20:continue
        z=sum(x*cmath.exp(2j*math.pi*i/20) for i,x in enumerate(v));c=round(cmath.phase(z)/(2*math.pi)*20)%20;W.append([v[(c+j-10)%20] for j in range(20)])
    print(f,L[-1].split(' N4')[0],'readings',len(L),'| points %.0f then %.0f | busiest %.3f then %.3f | widest/narrowest %.1f then %.1f'%(m(N[:h]),m(N[h:]),m(b[:h]),m(b[h:]),m(r[:h]),m(r[h:])))
    print('  average V, second half, centred:',' '.join('%.2f'%m([w[j] for w in W]) for j in range(20)));print('  ratio',[round(x,1) for x in r[::3]])
