"""Join deterministic replay evidence, scoring self-tests and fixed marks."""
from queue64 import *
import review64
def register(folder):
    check(__debug__ and not RUN.exists() and not LOCK.exists(),'registration only')
    r=read(folder/'validated.json')
    check(r['engine']==identity() and r['queue']==sha(HERE/'queue64.py'),'implementation changed after replay')
    check(r['tests']==read(folder/'replay.json') and r['checkpoint'],'preflight records')
    check(read(folder/'block_00000000'/'verified.json')['items']==read(PARENT/'verified.json')['items'],'lineage roundtrip')
    for i,x in enumerate(r['tests']):
        check(x['id']==(i//2 if i<4 else i-4),'stream id')
        check(x['attempts']==sum(G.attempts(schedule(x['label'],n)) for n in range(1,9)),'test lengths')
        if i>=4:check(x['initial_N41']==64000,'64k fixture')
    review64.score_check()
    r.update(scoring=True,scorer_hash=sha(HERE/'review64.py'),validation_sha=sha(folder/'validated.json'),
             recorded=now(),free_bytes=storage())
    d.write(HERE/'validation.json',r)
    prepare()
if __name__=='__main__':register(Path(sys.argv[1]))
