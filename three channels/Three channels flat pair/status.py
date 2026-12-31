"""Read-only progress. Verify last saved pair without reading a gravity estimate."""
import json,hashlib,datetime as dt
from pathlib import Path
import psutil
base=Path(__file__).resolve().parent
run=Path('C:/cdt_phase_test/ordinary3_Fresh16k01')
def read(p):return json.loads(p.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
launch=read(run/'launch.json')
assert launch['lock']==sha(base/'PRELAUNCH.json')==(base/'PRELAUNCH.sha256').read_text().split()[0]
conf=read(base/'PRELAUNCH.json')
assert conf==read(run/'design.json')
phase='measurement' if (run/'measurement').exists() else 'settle'
folder=run/phase
checkpoints=sorted(folder.glob('block_*/verified.json'))
last=read(checkpoints[-1])
assert last['signature']==conf['signature']
for j,it in enumerate(last['items']):
    assert sha(checkpoints[-1].parent/it['file'])==it['sha256'] and it['state']['id']==j
if last['epoch']>0:assert all(last['streams']) and len(set(last['streams']))==2
with (folder/'profiles.jsonl').open('rb') as f:
    f.seek(max(0,f.seek(0,2)-32768))
    parts=f.read().split(b'\n')
    r=json.loads(parts[-2])
assert len(r['slots'])==2 and all(sum(map(sum,s))==4*28160 for s in r['stats'])
done=r['sweeps']+80000*(phase=='measurement')
start=dt.datetime.fromisoformat(launch['when'])
now=dt.datetime.now().astimezone()
live=psutil.pid_exists(launch['pid']) and 'pair.py' in psutil.Process(launch['pid']).cmdline()
print('time',now,'phase',phase,'sweeps',r['sweeps'],'total',done,'of',280000,'k4',r['k4'])
print('PID',launch['pid'],'live',live,'last hash-checked pair',last['epoch'],'N41',[x['N41'] for x in r['slots']])
print('complete',(run/'complete.json').exists(),'stderr bytes',(base/'pair.err').stat().st_size)
if live and done: print('constant speed ETA',start+(now-start)*(280000/done))
