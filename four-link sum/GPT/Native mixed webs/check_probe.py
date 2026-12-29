"""Exercise the C diagnostic's integer logic under node after replacing declarations.
No native C compiler required. Compare both C loops with the independent Python count."""
from cut import *
import subprocess
header=Path('hinge_probe.h').read_text()
script=header.replace('static int ','function ').replace('static void ','function ').replace('long long *result','result').replace('int ','let ').replace('in[','incoming[')
for args in ('x','x,i,k,j'):
    script=script.replace('('+','.join('let '+a for a in args.split(','))+')','('+args+')')
script+="""
const [out,incoming]=JSON.parse(require('fs').readFileSync(0,'utf8')),N=out.length;
for(let i=0;i<N;i++)if(!h9_ports_ok(i))throw Error('inverse');
let result=[];h9_count(result);console.log(JSON.stringify(result));
"""
def test(w):
    ix={v:i for i,v in enumerate(w.A)}
    u=[[[ix.get(j,-1) for j in a[x]] for x in ix] for a in [w.A,w.B]]
    r=subprocess.run(['node','-e',script],input=json.dumps(u),text=True,check=True,capture_output=True)
    o=json.loads(r.stdout);z=w.stats()['hinge_turn']
    assert o==[z.get(k,0) for k in ('open','closed','mismatch','degenerate')]
    print(o)
w=F();test(w)
w.add(O,0,'y');test(w)
w.rem('y',0);w.rem(O,0);test(w)
w.add(shift(O,0,-1),0,O)
for i in range(6):
    w.add(shift(O,1+i//2,1 if i%2 else -1),0,i)
w.add(O,0,'center');test(w)
