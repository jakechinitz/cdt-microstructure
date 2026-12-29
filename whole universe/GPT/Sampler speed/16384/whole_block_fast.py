"""No sweeps. Hold a valid relabelling fixed while enlarging its vertex star."""
from whole_probe import compile_tree,suite,here,save,os,sp,sys
from verify import previous,expand
def edit(name,s):
 if name=='longrun_k.h':
  test=(here/'whole_inverse.h').read_text().split('static void verify_inverse')[0]+(here/'whole_block_fast.h').read_text()
  s=s.replace('int main(int argc,char**argv){',test+'\nint main(int argc,char**argv){')
  s=s.replace(' correcting=1;\n char part[300]', ' correcting=1;\n assert(maxs==0);verify_block();return 0;\n char part[300]')
  assert s.count('verify_block();')==1
 return s
if __name__=='__main__':
 sub=here/'blockFastWhole10'
 compile_tree(sub,here/'whole10',edit)
 env={a:b for a,b in os.environ.items() if a not in ('KK','DD','LL')}
 start=int(sys.argv[1])
 out=suite/('blockFast'+str(start))
 save(out/'angle.dat',(here/'angle.dat').read_bytes())
 save(out/'input.state',expand(previous(10,'even',start).read_bytes(),10))
 args=[str(sub/'native.exe'),'unused','unused','137','1e9','0','16384','1','input.state']
 p=sp.run(args,cwd=out,env=env,capture_output=True,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
 print(p.returncode,p.stderr.decode(),flush=True)
 save(out/'block.log',p.stderr)
 p.check_returncode()
 save(out/'pass.txt',b'passed\n')
