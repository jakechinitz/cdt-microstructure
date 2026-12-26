from rerun import *
def sweep():
    logs=[]
    for delta in [-4,0,4,8]:
        R=tableset('bounded')
        for a in R:
            assert a['end']<=34+delta
            a['L']+=delta
            a['rules'][0]['V']+=delta*a['m']**3
        for D in ([272,408] if delta else [271,272,273,408]):
            T=info(R,0,D,125,.001)
            for tol,mode in product([.001,.0001],['action','count']):
                r,prob=measure(T,0,D,125,tol,'both',mode)
                r['rule']='bounded';r['packet']=34+delta
                print(34+delta,D,tol,mode,r.get('episodes'),flush=True)
                logs.append(r)
            del T;gc.collect()
    csvout(folder/datetime.now().strftime('timing_%Y%m%d_%H%M%S.csv'),logs)
if __name__=='__main__':sweep()
