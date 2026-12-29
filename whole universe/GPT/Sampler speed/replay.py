from compare import *
from advance import advance,sha
def test(name,source,goal,steps,target):
 z=advance(source,'checks/'+name+'_'+str(time.time_ns()),steps,target)
 key=name.split('_')[0]
 a=dict(z,stem=str(goal)[:-6],cpu=1,wall=1,key=key)
 b=dict(z,cpu=1,wall=1,key=key)
 # The reference is an archived output. No simultaneous timing comparison.
 verify_files(a,b)
 print(name,steps,'sweeps verified, elapsed %.2fs'%z['elapsed'],flush=True)
if __name__=='__main__':
 a=json.loads((root/'verified/hump2048_0200000.json').read_text())
 assert sha(root/a['state'])==a['sha256']
 test('hump2048x10_production',root/a['source'],root/a['state'],a['sweep']-a['begin'],2048)
 test('hump4096x20_pilot',root/'Twenty/pilot/hump4096_100.state',root/'Twenty/pilot/hump4096_200.state',100,4096)
