from manage20 import *
from unittest.mock import patch
# In-memory gate test. No placeholder files in production directories.
D={}
def add(n,base):
 p=Path('fixture')/'verified'/(n+'_%07d.json'%(base+limit))
 D[str(p)]=dict(completed=limit,sweep=base+limit,state=n+'.state',sha256=hashlib.sha256(n.encode()).hexdigest())
with patch.object(Path,'is_file',lambda p:str(p) in D),patch.object(Path,'read_text',lambda p:json.dumps(D[str(p)])),patch.object(Path,'read_bytes',lambda p:p.stem.encode()):
 q=Path('fixture')
 assert not ready(q)
 add('even2048',0)
 assert not ready(q)
 add('hump2048',100000)
 assert ready(q)
 print('Gate stays closed at 0/2, 1/2 and opens at 2/2 with inherited sweep offset.')
print('Real release gate:',ready())
preflight()
