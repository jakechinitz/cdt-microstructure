from third import alter as prior
def alter(s,p,version):
 s=prior(s,p,version)
 if version.endswith('c'): return s
 if p.name=='scan_kernel.h':
  a=s.index('if(!certified)ok=touched(')
  b=s.index('if(ok)ok=testweight',a)
  s=s[:a]+'ok=touched(A,no+nn_);'+s[b:]
  s=s.replace('static int certified=0;','')
 if p.name in ['spatial.h','moveK.h']:
  s=s.replace('certified=1;int ok=doit(1.);certified=0;','int ok=doit(1.);')
 if p.name=='batch.h':
  # When event logging is disabled, the end digest only feeds an unused diagnostic.
  # The begin hash and the exact reverse-state assertion stay unconditional.
  s=s.replace('\n digest(end);','\n if(testing||batches)digest(end);else np=0;')
  s=s.replace('int different=memcmp(begin,end,sizeof(begin))!=0;', 'int different=(testing||batches)&&memcmp(begin,end,sizeof(begin))!=0;')
 return s
