from pathlib import Path
import sys,csv
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent))
from build30 import compile_tree,here,save,os,sp
from verify import previous
from control_replay import expand
def edit(name,s):
 if name=='longrun_k.h':
  s=s.replace('int main(int argc,char**argv){',(home/'contact.h').read_text()+'\nint main(int argc,char**argv){')
  s=s.replace(' correcting=1;\n char part[300]', ' correcting=1;\n assert(maxs==0);screens();return 0;\n char part[300]')
  assert s.count('screens();')==1
 return s
if __name__=='__main__':
 for kind in ['whole','guarded']:
    sub=home/('audit'+kind)
    compile_tree(sub,here/(kind+'10'),edit)
    out=home/'contact'
    save(out/'input.state',expand(previous(10,'even',100000).read_bytes(),10))
    save(out/'angle.dat',(here/'angle.dat').read_bytes())
    env={a:b for a,b in os.environ.items() if a not in ('KK','DD','LL')}
    p=sp.run([str(sub/'native.exe'),'u','u','137','1e9','0','8192','1','input.state'],cwd=out,env=env,capture_output=True,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
    print(p.returncode,p.stderr.decode()[:600],flush=True)
    p.check_returncode()
    save(out/(kind+'.csv'),p.stdout)
    a=list(csv.DictReader(p.stdout.decode().splitlines()))
    print(kind,len(a),sum(int(r['plan']) for r in a),sum(int(r['legal']) for r in a))
    for r in a:
        if r['high']=='1' or r['combined']=='1':print(','.join(r.values()))
    if kind=='whole':first=a
    else:print('different',sum(a!=b for a,b in zip(first,a)))
