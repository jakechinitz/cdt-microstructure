"""Independent deterministic unit checks, with no production sweeps."""
from whole_verify import suite,previous,expand
from build30 import compile_tree,here,save,sha,json,sp,os
import sys,inspect
def edit(name,s):
 if name=='correct.h':
  a='static int testweight(int (*A)[5],int n){'
  assert s.count(a)==1
  s=s.replace(a,'static int inject_failure,probed_weight;\n'+a+'\n probed_weight++;if(inject_failure)return 0;')
 if name=='longrun_k.h':
  s=s.replace('int main(int argc,char**argv){',(here/'whole_probe.h').read_text()+'\nint main(int argc,char**argv){')
  s=s.replace(' correcting=1;\n char part[300]', ' correcting=1;\n assert(maxs==0);patch_probe();return 0;\n char part[300]')
  assert s.count('patch_probe();')==1
 return s
def check(k):
 sub=here/('probeWhole'+str(k))
 compile_tree(sub,here/('whole'+str(k)),edit)
 out=suite/('probe'+str(k))
 save(out/'angle.dat',(here/'angle.dat').read_bytes())
 if k==10:
  save(out/'input.state',expand(previous(10,'even',88800).read_bytes(),10))
 else:
  import stress_start as ss
  code=inspect.getsource(ss.make).replace('1,2,3,4,4,4,3,2,1','1,2,3,4,14,4,3,2,1').replace('min(n,110)','n')
  env=dict(vars(ss));exec(code,env)
  txt,wind,profile,_=env['make'](20)
  assert max(profile)>2048
  save(out/'fixture.txt',txt);save(out/'fixture.wind',wind)
 if 'build' in sys.argv:return
 args=[str(sub/'native.exe'),'unused','fixture','137','1e9','0',str(8192 if k==10 else 16384),'1','input.state' if k==10 else '-']
 env={a:b for a,b in os.environ.items() if a not in ('KK','DD','LL')}
 p=sp.run(args,cwd=out,env=env,capture_output=True,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
 print(k,p.returncode,p.stderr.decode(),flush=True)
 p.check_returncode()
 save(out/'probe.log',p.stderr)
if __name__=='__main__':
 for k in (10,20):check(k)
