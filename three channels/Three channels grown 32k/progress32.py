"""Read-only checkpoint health and volume report. No scoring."""
from grow3 import *
def main():
    conf=verify()
    launch=read(run/'launch.json')
    check(launch['lock']==sha(LOCK) and read(run/'design.json')==conf,'run identity')
    pid=launch['pid']
    print('PID',pid,'live',psutil.pid_exists(pid),'launched',launch['when'])
    older=read(src/'verified.json')
    opening=read(run/'ramp/block_00000000/verified.json')
    check(all(opening[t]==older[t] for t in ('items','streams','random','signature')),'parent handoff')
    done=0
    for label,limit in phases:
        home=run/label
        if not (home/'profiles.jsonl').exists():break
        newest=sorted(home.glob('block_*/verified.json'))[-1]
        data=read(newest)
        check(data['signature']==conf['signature'] and len(set(data['streams']))==2,'engine or streams')
        print(label,'verified checkpoint',data['epoch'],'of',limit)
        for i,b in enumerate(data['items']):
            f=newest.parent/b['file'];check(sha(f)==b['sha256'],'hash')
            g=d.load_start(f);g.audit();m=g.info()
            check(d.state(dict(id=i,g=g,m=m,q=d.score(m)))==b['state'],'audit')
            print('web',i+1,'N41',m['N41'],'N32',m['N32'],'target',target(label,data['epoch']))
        done+=data['epoch']
    print('Checkpointed sweeps per web',done,'of',sum(dict(phases).values()))
    print('Scoring', 'complete' if list(run.glob('score_*/results.json')) else 'pending')
if __name__=='__main__':main()
