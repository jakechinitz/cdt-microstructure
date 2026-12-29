"""Finite inverse test, force the Metropolis coin only, no sampler sweeps."""
from whole_probe import compile_tree,suite,here,save,os,sp,sys
from verify import previous,expand
def edit(name,s):
 if name=='longrun_k.h':
  s=s.replace('int main(int argc,char**argv){',(here/'whole_inverse.h').read_text()+'\nint main(int argc,char**argv){')
  s=s.replace(' correcting=1;\n char part[300]', ' correcting=1;\n assert(maxs==0);verify_inverse();return 0;\n char part[300]')
  assert s.count('verify_inverse();')==1
 return s
if __name__=='__main__':
 sub=here/'inverseWhole10'
 compile_tree(sub,here/'whole10',edit)
 if 'build' in sys.argv:sys.exit(0)
 env={a:b for a,b in os.environ.items() if a not in ('KK','DD','LL')}
 start=int(sys.argv[1])
 out=suite/('inverse'+str(start))
 save(out/'angle.dat',(here/'angle.dat').read_bytes())
 save(out/'input.state',expand(previous(10,'even',start).read_bytes(),10))
 args=[str(sub/'native.exe'),'unused','unused','137','1e9','0','16384','1','input.state']
 p=sp.run(args,cwd=out,env=env,capture_output=True,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
 print(p.returncode,p.stderr.decode(),flush=True)
 save(out/'inverse.log',p.stderr)
 p.check_returncode()
 save(out/'pass.txt',b'passed\n')
