"""Stage the two tested Windows binaries alongside the existing sampler. Read old files only."""
from pathlib import Path
import hashlib, json
root=Path(__file__).resolve().parent
builds=[(10,'main.exe','manage.py','bf38a5329bd7c2b5257de7d069057bd6004463c3f2908b78a0cf61ef186bbcb7'),
        (20,'twenty.exe','manage20.py','1217c4f4f0b6da87c3cfe786e89982b2f8c41ecd9dec20bd4618f82345c74703')]
def store(p,b):
 if p.exists():assert p.read_bytes()==b,p
 else:
  with p.open('xb') as f:f.write(b)
for k,old,controller,expected in builds:
 d=root if k==10 else root/'Twenty'
 src=root.parent/'Sampler speed'/('fast%d'%k)/'test.exe'
 assert hashlib.sha256(src.read_bytes()).hexdigest()==expected
 name='native_fast%d.exe'%k
 store(d/name,src.read_bytes())
 s=(d/controller).read_text()
 assert s.count(old)==2
 s=s.replace(old,name)
 s=s.replace('limit=100000',f"""binary='{name}'
buildhash='{expected}'
assert hashlib.sha256(Path(binary).read_bytes()).hexdigest()==buildhash
limit=100000""")
 s=s.replace(' prev=record(n)\n',""" prev=record(n)
 assert prev and hashlib.sha256(Path(prev['state']).read_bytes()).hexdigest()==prev['sha256']
 assert state(prev['state'])['sweep']==prev['sweep']==offset[n]+prev['completed']
 print(stamp(),n,'restoring',prev['state'],prev['sweep'],binary,flush=True)
""")
 s=s.replace("prev=dict(s,begin=a","prev=dict(s,engine=binary,engine_sha256=buildhash,source_sha256=prev['sha256'],begin=a")
 compile(s,'manage_fast.py','exec')
 store(d/'manage_fast.py',s.encode())
 print(k,name,expected)
