from local_run import *
def assess(d):
    r=d['rows'];a,b=r[0],r[-1];j=d['jumps']
    return [round(f,7) for f in [b['scale'],b['h'],b['hsd'],b['logsd'],b['curvature'],b['constraint'],b['momentum'],b.get('wave',-1),
        max((abs(z['dV']) for z in j),default=0),sum(abs(z['dE']) for z in j),d['seconds']]]
if __name__=='__main__':
    o=dest('screen')
    for arg in sys.argv[1:]:
        if arg=='ref':
            a=reference(3,'mixed',3,21)
            with (o/'wave.npz').open('xb') as f:np.savez_compressed(f,ref=a)
            continue
        name,n,key,vac,T,start,link,style,compare,mult=arg.split(',')
        d=solve(int(n),int(key),float(vac),float(T),start,float(link),style,a if int(compare) else None,int(mult),trace=int(n)>18)
        print(name,assess(d),flush=True)
        write(o/(name+'.json'),d)
