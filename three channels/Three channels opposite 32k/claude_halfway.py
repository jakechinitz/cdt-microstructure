exec(open('/tmp/gr.py').read().split("if __name__=='__main__':")[0])
import json,os,sys
H=os.path.expanduser('~/mnt/');sys.dont_write_bytecode=True;sys.path.insert(0,H+'anchor_128k_2026-12-17/tools')
import read_71_a4_revised as a
f='ordinary3_Opposite32k01/paths/profiles.jsonl';W=[[] for _ in range(4)]
for l in open(H+f):
    if not l.endswith('\n'):break
    r=json.loads(l)
    if r['sweeps']%200==0:
        for j in range(4):W[j].append(dict(since=r['sweeps'],**r['slots'][j]))
e=W[0][-1]['since'];print('sweeps',e)
P=ex(f,(0,1,2,3),0,100000,'sweeps',200)
def hw(v):
    v=v-v.min();k=int(v.argmax());h=v[k]/2;o=[]
    for s in(1,-1):
        q=0
        while v[(k+s*(q+1))%40]>h:q+=1
        x,y=v[(k+s*q)%40],v[(k+s*(q+1))%40];o.append(q+(x-h)/(x-y))
    return sum(o)
for j,n in enumerate(('LowA','LowB','HighA','HighB')):
    print(n)
    out=[]
    for lo in range(0,e-19999,20000):
        w=[x for x in W[j] if lo<x['since']<=lo+20000];z=a.local(w,lo+10000);wd=np.mean([hw(np.array(x['nv'],float)) for x in w])
        out.append('L %.3f @%s-%s p%.2f%s w%.1f'%(z['L'],z['at'],z['last'],z['p'],' veto' if z.get('veto') else '',wd))
    print('  20k:',' | '.join(out))
    w=[x for x in W[j] if x['since']<=100000];z=a.local(w,50000);r=meas(P[:,j]);print('  0-100k L %.3f @%s-%s p %.3f U %s | width %.2f | gravity uncorrected R %.2f k1 %.4f w %.2f fit %.3f'%(z['L'],z['at'],z['last'],z['p'],z.get('U'),np.mean([hw(np.array(x['nv'],float)) for x in w]),r[3],r[2],r[0],r[4]))
