import json,os,sys,numpy as np
H=os.path.expanduser('~/mnt/');sys.dont_write_bytecode=True;sys.path.insert(0,H+'anchor_128k_2026-12-17/tools')
import read_71_a4_revised as a
R=H+'large_volume_2026-12-08/runs/'
for r in('H1','H2','H3','H4'):
    W=[]
    for l in open(R+r+'/op2_log.jsonl'):
        try:W.append(json.loads(l))
        except Exception:pass
    if r=='H1':print(list(W[-1])[:20])
    k='since' if 'since' in W[-1] else None
    s0=int(open(R+r+'/start_sweep.txt').read().split()[0])
    for x in W:x.setdefault('since',(x.get('sweep') or x.get('sw'))-s0)
    last=W[-1]['since'];out=[]
    for lo in range(0,int(last),100000):
        w=[x for x in W if lo<x['since']<=lo+100000]
        if len(w)<20:continue
        try:z=a.local(w,lo+50000);out.append('%d-%dk %.3f@%s'%(lo/1000,lo/1000+100,z['L'],z['at']))
        except Exception as e:out.append('%dk ?'%(lo/1000))
    print(r,'last',last,' | '.join(out),flush=True)
