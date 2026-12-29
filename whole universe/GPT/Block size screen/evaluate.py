from analyze import *
from scan_run import name
def comparison():
    out=[];precision=[];checks=[]
    for t in [512,1024,2048,0]:
        roots=stems(t) if t else ['carry_thin','carry_spread']
        a=[load(s) for s in roots]
        n=min(len(x)-1 for x,g in a)//4*4
        for stem,(x,g) in zip(roots,a):
            u=x[n//2+1:n+1];late=x[len(x)//2+1:]
            if not t:checks.append(verify(stem+'_'+str(int(x[-1]['sweep']))))
            r=dict(stem=stem,sweeps=n*10,secs=g[-1,1],block_accept=g[-1,3]/g[-1,2],total=int(g[-1,2]),accepted=int(g[-1,3]),peak400_whole=np.mean(x[1:]['peak']>400),peak400_late=np.mean(u['peak']>400),peak400_last=int(x[-1]['peak']),peak240_late=np.mean(u['peak']>=240),peak400_max=int(x['peak'].max()),min_skipped=np.mean(np.where(u['peak']>400,u['share']/5,0)))
            r.update({k:float(u[k].mean()) for k in keys})
            r.update({'alllate_'+k:float(late[k].mean()) for k in keys})
            r.update({k+'_drift':float(np.diff([z.mean() for z in np.split(u[k],2)])[0]) for k in keys})
            print(stem,*[round(r[k],4) for k in ['share','density','distance','noninteger','peak400_late','peak400_max','min_skipped','peak240_late','block_accept','distance_drift','noninteger_drift']],flush=True)
            out.append(r)
    save('detail.csv',out);save('carried_checks.csv',checks)
def length():
    out=[];groups=[]
    for l in range(3):
        u=[]
        for k in [0,1]:
            root=name(l,k,False);q,t=load(root)
            g=np.loadtxt(root+'.geom',delimiter=',')
            assert np.array_equal(g[:,0],q['sweep'])
            vals={key:q[key] for key in keys}
            vals.update(volume=g[:,1],weight=g[:,2],vshare=g[:,4],vdens=q['N0']/g[:,1])
            obs={key:x[501:] for key,x in vals.items()}
            u.append(obs)
            row=dict(stem=root,alpha=[.8,1.,1.2][l],accepted=int(g[-1,6]),peak400=np.mean(q['peak'][501:]>400))
            row.update({key:x.mean() for key,x in obs.items()})
            row.update({key+'_ess':ess(x) for key,x in obs.items()})
            print(root,*[round(row[z],4) for z in ['N4','volume','share','vshare','density','distance','noninteger','peak400']])
            out.append(row)
        test={key:rhat(np.array([x[key] for x in u])) for key in u[0]}
        print('Rhat',*[round(test[key],3) for key in ['volume','vshare','density','distance','noninteger']])
        groups.append(dict(alpha=[.8,1.,1.2][l],**test))
    save('length.csv',out);save('length_rhat.csv',groups)
if __name__=='__main__':comparison() if sys.argv[1]=='size' else length()
