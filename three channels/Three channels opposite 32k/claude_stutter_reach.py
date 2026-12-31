import json,os,numpy as np
H=os.path.expanduser('~/mnt/');W={}
def slot(f,js,lo,hi,name):
    A={j:[] for j in js}
    for l in open(H+f):
        if not l.startswith('{') or not l.endswith('\n'):continue
        k=int(l[l.index('"sweeps":')+9:].split(',')[0])
        if k%1000 or not lo<k<=hi:continue
        r=json.loads(l)
        for j in js:A[j].append((r['slots'][j]['O'],r['slots'][j]['nv']))
    for j in js:W[name[j]]=A[j]
slot('ordinary3_Fresh16k01/measurement/profiles.jsonl',(0,1),0,200000,['16k web1','16k web2'])
slot('ordinary3_Grown32k01/measurement/profiles.jsonl',(0,1),0,200000,['32k web1','32k web2'])
slot('ordinary3_Opposite32k01/paths/profiles.jsonl',(0,1,2,3),0,200000,['32k LowA','32k LowB','32k HighA','32k HighB'])
for r in('M64','R64','H1','H2','H3','H4'):
    x=[json.loads(l) for l in open(H+'large_volume_2026-12-08/runs/'+r+'/op2_log.jsonl') if l.endswith('\n')][-80:];W[('64k ' if '64' in r else '260k ')+r]=[(q['O'],q['nv']) for q in x]
S={}
for n,F in W.items():
    num=np.zeros(9);c=np.zeros(9);am=[]
    for O,v in F:
        O=np.log(np.array(O,float));v=np.array(v,float);K=len(O);m=v>.35*v.max();m&=np.roll(m,1)&np.roll(m,-1)
        s=(O-.5*(np.roll(O,1)+np.roll(O,-1)))*(-1.)**np.arange(K);am.append(s[m].std())
        for d in range(9):
            q=m&np.roll(m,-d);num[d]+=(s*np.roll(s,-d))[q].sum();c[d]+=q.sum()
    G=num/c;G/=G[0];S.setdefault(n.split()[0],[]).append(G[3:].sum());print('%-10s frames %3d layers %.0f | G(3..8)'%(n,len(F),c[0]/len(F)),' '.join('%5.2f'%x for x in G[3:]),'| reach %5.2f | size of s %.2f'%(G[3:].sum(),np.mean(am)))
for k,v in S.items():print(k,'mean reach %.2f'%np.mean(v),'each',np.round(v,2))
