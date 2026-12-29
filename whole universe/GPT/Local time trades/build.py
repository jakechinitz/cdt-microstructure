from pathlib import Path
def emit(p,d):
 with open(p,'x') as fp:fp.write(d)
emit('logic.h',Path('trade.h').read_text().split('\n',1)[1])
s=Path('../Time circle moves/run.c').read_text()
s=s.replace('#include "move.h"','#include "trade.h"').replace('for(int i=0;i<TG;i++)count+=RI(rate)==0?tent_step():step();','''for(int i=0;i<TG;i++){
   int branch=RI(12);
   if(!branch)count+=tent_step();
   else if(branch==1){if(rate)count+=local_step();}
   else count+=step();
  }''')
s=s.replace('coin_merge\\n','coin_merge,s2,s3,s4,t2,t3,t4\\n').replace('%lld\\n",t,splitn','%lld,%lld,%lld,%lld,%lld,%lld,%lld\\n",t,splitn').replace('legalcoin[0]);fflush','legalcoin[0],taken[1][2],taken[1][3],taken[1][4],taken[0][2],taken[0][3],taken[0][4]);fflush')
emit('run_local.c',s)
