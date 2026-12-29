"""Storage enlarged but gates set back to the original 1024, validation only."""
from whole_build import full,compile_tree,here,save
import sys
def control(name,s):
 s=full(name,s)
 if name=='scan_kernel.h':
  assert s.count('#define CAP PATCH_MAX')==1
  s=s.replace('#define CAP PATCH_MAX','#define CAP 1024')
 if name=='longk.c':
  assert s.count('n>PATCH_MAX')==1
  s=s.replace('n>PATCH_MAX','n>1024')
 return s
if __name__=='__main__':
 for k in (20,30):compile_tree(here/('guarded'+str(k)),here/('wide'+str(k)),control)
 save(here/'control_replay.py',(here/'whole_replay.py').read_text().replace("'whole','simple'","'whole','simple','guarded'").encode())
