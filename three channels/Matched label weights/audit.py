from validate import *
def audit():
    data=list(map(json.loads,open('accuracy.jsonl')))
    print('Checks by group, errors in log Z')
    for j in ['closed','patch']:
        a=[r for r in data if r['name'].startswith(j)]
        for case in cases:
            q=np.array([r[case] for r in a])
            err=abs(q[:,1:]-q[:,0:1])
            print(j,len(a),case,'MAE',np.round(err.mean(0),7),'max8',err[:,-1].max(),'max8/cell',max(err[:,-1]/np.array([r['n'] for r in a])))
    small=json.loads((here.parent/'Label trace and geometry/trace_results.json').read_text())
    for case,ref in zip(cases,['soft_J','hard','only_exclusion']):
        y=[]
        for name in 'AB':
            tt=small[name]['tets']
            A=dual(np.array(tt));ctr=fast.calc(A,np.zeros(len(A),np.int32),1)[0]
            x=np.bincount(degrees,weights=ctr*z[case]['w']).cumsum()[3:]
            y.append(x)
        print(case,'B-A',np.round(y[1]-y[0],7),'exact',small[ref]['log_ratio'])
    # Test counting under graph isomorphisms using the complete graph K5, then a relabelled graph.
    for m in (5,17):
        g=nx.complete_graph(m) if m==5 else nx.random_regular_graph(4,m,seed=1)
        A=nx.to_numpy_array(g,nodelist=list(range(m))).nonzero()[1].reshape(-1,4)
        obs=fast.calc(A,np.zeros(m,np.int32),1)[0]
        if m==5:
            for i,h in enumerate(pats):
                au=sum(1 for _ in nx.isomorphism.GraphMatcher(h,h).isomorphisms_iter())
                assert obs[i]==math.perm(5,len(h))//au
        p=np.random.default_rng(4).permutation(m)
        assert np.array_equal(obs,fast.calc(np.argsort(p)[A[p]],np.zeros(m,np.int32),1)[0])
    print('K5 and relabelling checks passed')
if __name__=='__main__':audit()
