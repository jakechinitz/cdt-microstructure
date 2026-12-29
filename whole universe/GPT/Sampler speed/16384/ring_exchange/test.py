from ring import *
from build30 import compile_tree,here,os,sp
def edit(name,s):
 if name=='longrun_k.h':
  s=s.replace('int main(int argc,char**argv){',(home/'probe.h').read_text()+'\nint main(int argc,char**argv){')
  s=s.replace(' correcting=1;\n char part[300]', ' correcting=1;\n assert(maxs==0);test_ring();return 0;\n char part[300]')
  assert s.count('test_ring();')==1
 return s
def run(sub,t):
 out=home/str(t)
 save(out/'angle.dat',(here/'angle.dat').read_bytes())
 args=[str(sub/'native.exe'),'unused','unused','137','1e9','0','8192','1','input.state']
 env={a:b for a,b in os.environ.items() if a not in ('KK','DD','LL')}
 p=sp.run(args,cwd=out,env=env,capture_output=True,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
 print(t,sub.name,p.returncode,p.stderr.decode().strip(),flush=True)
 if p.returncode:print(p.stdout[-200:])
 p.check_returncode()
 save(out/(sub.name+'.csv'),p.stdout)
 save(out/(sub.name+'.log'),p.stderr)
if __name__=='__main__':
 for engine in ('whole10','simple10'):
  sub=home/('test'+engine)
  compile_tree(sub,here/engine,edit)
  for t in times:
   run(sub,t)
   if engine=='simple10':assert (home/str(t)/'testwhole10.csv').read_bytes()==(home/str(t)/'testsimple10.csv').read_bytes()
