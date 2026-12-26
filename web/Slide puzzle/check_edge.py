import pickle,sys;sys.argv=['x','1.0'];src=open('screw.py').read();exec(src[:src.index('# candidates')])
d=pickle.load(open('sol_both.pkl','rb'));full=(set(web)-set(d['reg']))|set(d['sol']);cn=collections.Counter()
inner={s for s in full if rho(np.mean([pos(v) for v in s],0))<r+.25}|set(d['sol'])
for s in full:
    for w,g in walls(s): cn[w,g]+=1
bad=sum(1 for s in inner for w,g in walls(s) if not(cn[w,1]==1 and cn[w,-1]==1));im,re=isok(list(full));ed={canon([a,b]) for s in full for a,b in itertools.combinations(s,2)}
vs={(v[0],v[2]) for s in d['sol'] for v in s};mis=[(q,k) for q in vs for k in range(4) if canon([(q[0],0,q[1],0),Lk.nx((q[0],0,q[1],0),k)]) not in ed]
st=sum(len({sum(v) for v in s})<5 for s in d['sol'])
print('CHECK of the edge: pieces per repeat',len(full),'| impossible imaginary',(~im).sum(),'real',(~re).sum(),'| walls not used once from each side',bad,'| events in new part',len(vs),'outputs not joined',len(mis),'| new-part pieces with a same-tick pair',st,'(before',sum(len({sum(v) for v in s})<5 for s in d['reg']),')')
