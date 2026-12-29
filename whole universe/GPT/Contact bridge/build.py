from pathlib import Path
import sys,subprocess
src=Path('../Paired faces')
def put(f,s):
    p=Path(f)
    if not p.exists():p.write_text(s)
    assert p.read_text()==s
for f in ['angle.dat','scan_kernel.h','correct.h']:put(f,(src/f).read_text())
s=(src/'paired.c').read_text().replace('int main(int argc','#include "bridge.h"\n#include "audit.h"\nint main(int argc').replace('argc==14','argc==15')
s=s.replace(' int i=0;clock_t start=', ''' int level=atoi(argv[14]);assert(level>=-3&&level<=12);
 if(level<0&&level!=-3)return witnessC(level,argv[7]);
 if(level==-3){auditC=1;level=2;}
 sprintf(fn,"%s.events",argv[7]);events=fopen(fn,"wx");assert(events);
 fprintf(events,"sweep,index,split,x,y,h,M,Mnew,dx,dxnew,nnew,oldclass,newclass,ratio\\n");
 int i=0;clock_t start=''')
s=s.replace('acc+=r<4?', '''surgery_index=j;surgery_sweep=i+1;
    if(r>=14&&r<14+level)acc+=auditC?roundtripC():attemptC();
    else acc+=r<4?''')
s=s.replace('fclose(tr);if(save)', '''fclose(tr);fclose(events);
 for(int l=0;l<=1;l++)fprintf(stderr,"stats,%d,%lld,%lld,%lld,%lld,%lld,%lld\\n",l,trialsC[l],candidateC[l],passC[l],okC[l],directC[l],roundC);
 if(save)''')
assert 'attemptC' in s and 'witnessC' in s
put('bridge.c',s)
subprocess.run([sys.argv[1],'cc','-O3','-march=native','bridge.c','-o','bridge.exe'],check=True)
