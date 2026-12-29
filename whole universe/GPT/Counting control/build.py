from pathlib import Path
import subprocess,sys
old=Path('../Fragmentation')
def put(fn,s):
    p=Path(fn)
    if not p.exists():p.write_text(s)
    assert p.read_text()==s
for fn in ['angle.dat','scan_kernel.h']:put(fn,(old/fn).read_text())
s=(old/'correct.h').read_text().replace('double v,z;double diff=diffweight(fresh,&v,&z);','double v,z;double diff=diffweight(fresh,&v,&z);z+=(K0-log(4.))*N0;')
put('correct.h',s)
s=(old/'screen.c').read_text().replace('argc==11','argc==13').replace('EPS=.0005;','EPS=atof(argv[12]);').replace('K0=log(4.);','assert(alpha==1.);K0=atoi(argv[11])?log(4.):0.;')
s=s.replace('int i=0;clock_t start=clock();', '''sprintf(fn,"%s.bin",argv[7]);FILE*tr=fopen(fn,"wbx");assert(tr);
 int i=0;clock_t start=clock();''').replace('if(save&&i%200==0)save2(argv[7],i);','''if(i%20==0){
 int head[2]={i,N4};fwrite(head,4,2,tr);
 for(int b=0;b<N4;b++){
 int *p=C[alive[b]],j=5;short a[15];for(int k=0;k<5;k++)a[k]=p[k];
 for(int k=0;k<5;k++)for(int l=k+1;l<5;l++)a[j++]=raw(p[k],p[l]);
 assert(fwrite(a,2,15,tr)==15);}
 }''').replace('if(save&&i%200)save2(argv[7],i);','fclose(tr);if(save)save2(argv[7],i);')
assert 'z+=(K0' in Path('correct.h').read_text() and 'fclose(tr)' in s and 'argv[12]' in s
put('control.c',s)
subprocess.run([sys.argv[1],'cc','-O3','-march=native','control.c','-o','control.exe'],check=True)
