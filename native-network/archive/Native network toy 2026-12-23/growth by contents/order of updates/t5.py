src=open('/tmp/order/t4.py').read().split("for nm,W_ in")[0];exec(src)
def cells(s,m): n=len(s)//4;return {m[0],m[2],n+s[m[:2]][0],n+s[m[2:4]][0]}
def okmove(z,y): # is the step z -> y allowed
    d=nloops(y)-nloops(z);return legal(y) and d not in (6,-6) and holes(y)==holes(z)
for nm,G_ in (('sphere 20',L1),('torus 26',pl[1])):
    c=Counter();jc=Counter()
    for s in G_.values():
        N1=nbrs(s,'corrected');
        for x,(f,zf) in enumerate(N1):
            for g,zg in N1[x+1:]:
                if {f[:2],f[2:4]}&{g[:2],g[2:4]}: c['same connection']+=1;continue
                e=dict(zf);e[g[:2]]=zg[g[:2]];e[g[2:4]]=zg[g[2:4]];n_=len(cells(s,f)&cells(s,g));good=okmove(zf,e);c['share %d cells'%n_,'both orders' if good else 'neither/second step illegal']+=1
        n=len(s)//4
        for f,zf in N1:
            for k in random.Random(1).sample(sorted(s),6):
                if k in (f[:2],f[2:4]): continue
                t=len({k[0],n+s[k][0]}&cells(s,f));u=insert(s,k);e=dict(u);e[f[:2]]=zf[f[:2]];e[f[2:4]]=zf[f[2:4]];jc['joining and swap share %d cells'%t,'same either way' if okmove(u,e) else 'swap no longer allowed after joining']+=1
    print(nm);[print('   ',k,v) for k,v in sorted(c.items(),key=str)];[print('   ',k,v) for k,v in sorted(jc.items(),key=str)];print('   %.0fs'%(time.time()-t0),flush=True)
