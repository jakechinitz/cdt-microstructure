import sys,subprocess
from pathlib import Path
def swap(x,a,b):
    assert x.count(a)==1,(a,x.count(a))
    return x.replace(a,b)
def write(f,x):
    p=Path(f)
    if p.exists():assert p.read_text()==x
    else:p.write_text(x)
def build():
    k=Path('../Local time trades/k_guard.c').read_text()
    k=swap(k,'#include "fixed_guard.h"','#include "../Local time trades/fixed_guard.h"\n#include "correct.h"')
    k=swap(k,'#include "checked_meas.h"','#include "../Local time trades/checked_meas.h"')
    k=swap(k,' int oe[ROLLBACK_EDGES]', ' before(old_,no);\n int oe[ROLLBACK_EDGES]')
    k=swap(k,'if(ok&&FIX)ok=guard();','if(ok)ok=testweight(nw,nn_);if(ok&&FIX)ok=guard();if(ok)commit_weight();')
    k=swap(k,'int sv=h->l;h->l=p[0]<p[1]?l2:-l2;static int A[64][5];for(int i=0;i<n;i++)memcpy(A[i],C[o[i]],20);if(touched(A,n)){','int sv=h->l;static int A[64][5];for(int i=0;i<n;i++)memcpy(A[i],C[o[i]],20);before(A,n);h->l=p[0]<p[1]?l2:-l2;if(touched(A,n)&&testweight(A,n)){commit_weight();')
    k='#include <stdio.h>\n#include <stdlib.h>\n#include <assert.h>\n#undef assert\n#define assert(x) do{if(!(x)){fprintf(stderr,"FAIL %s line %d %s\\n",__FILE__,__LINE__,#x);exit(39);}}while(0)\n'+k
    write('scan_kernel.h',k)
    m=Path('../Local mixing/mix.c').read_text()
    head=Path('../Local mixing/monitor_head.h').read_text().replace('../Local time trades/k_guard.c','scan_kernel.h')
    m=swap(m,'#include "monitor_head.h"',head)
    m=swap(m,'int nz=np;np=0;','int nz=np;np=0;before(B,sizeB);')
    m=swap(m,'if(touched(B,sizeB)){','if(touched(B,sizeB)&&testweight(B,sizeB)){commit_weight();')
    w=Path('timed.c').read_text()
    w=swap(w,'#include "../Local mixing/mix.c"',m)
    w=swap(w,'assert(argc==10);','assert(argc==11);readangle(atoi(argv[10]));')
    w=swap(w,'measure2(0,0);','char fn[240];sprintf(fn,"%s.geom",argv[7]);diag=fopen(fn,"wx");assert(diag);total=countpart(NULL,N4,1);correcting=1;measure2(0,0);report_measure(0);')
    w=swap(w,'measure2(i,acc);','measure2(i,acc);report_measure(i);')
    write('scan.c',w)
if __name__=='__main__':
    build()
    subprocess.run([sys.argv[1],'cc','-O3','-march=native','scan.c','-o','scan.exe'],check=True)
