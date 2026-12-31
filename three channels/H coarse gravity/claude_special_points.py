import json,os,numpy as np
H=os.path.expanduser('~/mnt/');R=H+'large_volume_2026-12-08/runs/'
def show(lab,W):
    S=np.array([sum(x['O'])/x['N4'] for x in W]);M=np.array([max(x['O'])/x['N4'] for x in W]);E=[]
    for x in W:
        o=np.array(x['O'],float);n=np.array(x['nv'],float);k=np.argsort(-n)[:max(3,int((n>n.max()/2).sum()))];E.append((o[k].sum()/x['N4'])/(n[k].sum()/n.sum()))
    b=[y.mean() for y in np.array_split(S,8)];print('%-22s frames %4d | S %.1f%% +- %.1f | single busiest %.2f%% | hump layers only %.1f%% | halves %.1f %.1f'%(lab,len(W),100*S.mean(),100*np.std(b,ddof=1)/8**.5,100*M.mean(),100*np.mean(E),*(100*y.mean() for y in np.array_split(S,2))),flush=True);return S.mean()
out={}
for r in('M64','R64','H1','H2','H3','H4'):
    W=[]
    for l in open(R+r+'/op2_log.jsonl'):
        try:W.append(json.loads(l))
        except Exception:pass
    e=W[-1]['sweep'];out[r]=show('r=3 '+r,[x for x in W if x['sweep']>e-(200000 if r[0]=='H' else 150000)])
for d,lab,lo,ph in(('ordinary3_Fresh16k01','r=3 flat 16k web',100000,'measurement'),('ordinary3_Grown32k01','r=3 grown 32k web',100000,'settle')):
    W=[[],[]]
    for l in open(H+d+'/%s/profiles.jsonl'%ph):
        if not l.endswith('\n'):break
        r=json.loads(l)
        if r['sweeps']>lo and r['sweeps']%200==0:
            for j in(0,1):W[j].append(r['slots'][j])
    for j in(0,1):show('%s %d'%(lab,j+1),W[j])
print('H3,H4 over H1,H2: %.2f'%((out['H3']+out['H4'])/(out['H1']+out['H2'])))
