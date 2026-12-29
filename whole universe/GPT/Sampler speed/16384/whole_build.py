"""Remove the independent 1024-piece limit on a star. Old trees stay intact."""
from build30 import compile_tree,here,save,sha,json
import sys
def full(name,s):
 def rep(a,b):
  nonlocal s
  assert s.count(a)==1,(name,a)
  s=s.replace(a,b)
 if name=='scan_kernel.h':
  rep('#define FRAME_CAP 24576','#define FRAME_CAP 24576\n#define PATCH_MAX FRAME_CAP')
  rep('#define ROLLBACK_EDGES 11000','#define ROLLBACK_EDGES (10*PATCH_MAX)\n _Static_assert(ROLLBACK_EDGES >= 2*MV+1,"pending spokes");')
  rep('old_[1024][5],nw[1024][5]','old_[PATCH_MAX][5],nw[PATCH_MAX][5]')
  rep('#define CAP 1024','#define CAP PATCH_MAX')
  rep('int q[CAP],seen[CAP]={0},m=0,total=0;', 'static int q[CAP],seen[CAP];memset(seen,0,nt*sizeof(int));int m=0,total=0;')
  if 'ids_old[1024]' in s:rep('int ids_old[1024];','static int ids_old[PATCH_MAX];')
  rep('int oe[ROLLBACK_EDGES][3],ow[ROLLBACK_EDGES],noe=0,cs[1024];','static int oe[ROLLBACK_EDGES][3],ow[ROLLBACK_EDGES],cs[PATCH_MAX];int noe=0;')
  rep('static int A[2048][5];','static int A[2*PATCH_MAX][5];')
  rep('if(N4+nn_-no>MC)return 0;', 'assert(no>=0&&no<=PATCH_MAX&&nn_>=0&&nn_<=PATCH_MAX);if(N4+nn_-no>FRAME_CAP)return 0;')
  rep('static void setp(int u,int v,int l){','static void setp(int u,int v,int l){assert(np>=0&&np<ROLLBACK_EDGES);')
  assert '1024' not in s
 if name=='longk.c':
  rep('B[1024][5]','B[PATCH_MAX][5]')
  rep('if(!n||n>1024)return 0;','if(!n||n>PATCH_MAX)return 0;')
  if 'list[1024]' in s:rep('list[1024]','list[PATCH_MAX]')
  assert '1024' not in s
 return s
def runner():
 s=(here/'run_large.py').read_text()
 assert s.count("'both','proof'")==1
 save(here/'whole_run.py',s.replace("'both','proof'","'both','proof','whole','simple'").encode())
def build(k):
 for target,base in [('whole','wide'),('simple','ref')]:
  compile_tree(here/(target+str(k)),here/(base+str(k)),full)
if __name__=='__main__':
 assert __debug__
 runner()
 for k in [20,30,10]:
  if k==10:
   for e,b in [('whole','fast'),('simple','ref')]:compile_tree(here/(e+'10'),here/(b+'10'),full)
  else:build(k)
