from subdivide import *
def main():
    ref=np.asarray(json.loads((here/'controls.json').read_bytes())['stats']['response'])
    for deep in (False,True):
        guard.gate()
        x,T=subdivide(deep);ids,t=peel(x,T,True)
        assert len(ids)==120 and set(map(tuple,t))==set(map(tuple,unit600()[1]))
        X,E,d=chart(t)
        assert topology(X,t,E)['chart_ok'] and np.max(np.abs(response(X,E)['response']-ref))<1e-8
    print('Round recovery passed',flush=True)
    results=[]
    for sw in times:
        for pid in pids:
            guard.gate()
            ts,_,info=get(pid,sw)
            for k,T in enumerate(ts):
                raw=json.loads((here/f'slice_{pid}_{sw}_{k}.json').read_bytes())
                y,full,d=chart(T)
                ids,t=peel(y,T,True)
                X,E,data=chart(t);geom=topology(X,t,E)
                r=response(X,E)
                old=response(y[ids],E)
                delta=np.abs(old['response']*np.sqrt(len(E))-np.array(raw['response'])*np.sqrt(len(full)))
                results.append(dict(**info,k=k,**data,**geom,**r,reconstruction_max=delta.max(),
                    reconstruction_relative=float(delta.max()/(np.sqrt(len(full))*raw['response'][0])),
                    min_per_edge=r['response'][-1]/ref[-1],min_total=r['response'][-1]/ref[-1]*np.sqrt(len(E)/720)))
    put(here/'core.json',results)
    print('abs degree 1',sum(abs(x['degree'][0])==1 for x in results))
    print('charts',sum(x['chart_ok'] for x in results))
    for key in ('inverted','arc99','condition','min_per_edge','min_total','reconstruction_relative','reconstruction_max'):
        print(key,np.percentile([x[key] for x in results],[0,50,100]))
if __name__=='__main__':
    job=guard.limit()
    main()
