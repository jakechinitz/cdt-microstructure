import json,sys,os
sys.dont_write_bytecode=True;sys.path.insert(0,os.path.expanduser('~/mnt/anchor_128k_2026-12-17/tools'))
import read_71_a4 as a
os.chdir(os.path.expanduser('~/mnt/Sol and Fable/02 Research/Boundary growth 2026-12-25/R5 200k'))
for n in('C40','C40B','C15','C15B'):
    R=[json.loads(l) for l in open(n+'_metrics.jsonl') if l.strip().endswith('}')]
    for r in R:r['since']=r['sweep']-800800
    e=R[-1]['since']
    for A,B in((0,e//2),(e//2,e),(e-40000,e)):
        w=[dict(since=r['since'],nv=r['nv'],O=r['O']) for r in R if A<r['since']<=B]
        try:m=a.local(w,(A+B)//2);print(n,A,B,'L %.3f p %.3f slices %s-%s U %.3f'%(m['L'],m['p'],m['at'],m['last'],m['U']))
        except Exception as x:print(n,A,B,'reader said:',x)
