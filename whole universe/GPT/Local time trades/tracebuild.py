from pathlib import Path
h=Path('hop.h').read_text()
h=h.replace('static int hop_step(void){','static Hop lastHop;\nstatic double acceptedA;\nstatic int hop_step(void){').replace('splitn=sp;mergen=mg;', 'if(ok){lastHop=h;acceptedA=lastA;}splitn=sp;mergen=mg;')
with open('tracehop.h','x') as f:f.write(h)
s=Path('run_hop.c').read_text()
s=s.replace('hop.h','tracehop.h').replace('int main(','''static void pack(FILE *f){
 fwrite(&N4,4,1,f);
 for(int j=0;j<N4;j++){
  int *p=C[alive[j]];fwrite(p,4,5,f);
  for(int k=0;k<5;k++)for(int l=k+1;l<5;l++)fputc(raw(p[k],p[l])+1,f);
 }
}
int main(''').replace('char file[256];','char file[256];sprintf(file,"%s_events.bin",argv[6]); FILE *b=fopen(file,"wbx");if(!b)return 91;').replace('if(rate)count+=hop_step();','''if(rate&&hop_step()){
   count++;int p[5]={t,i,lastHop.a.x,lastHop.a.y,lastHop.a.spatial};
   fwrite(p,4,5,b);fwrite(&lastHop,sizeof(Hop),1,b);fwrite(&acceptedA,8,1,b);pack(b);
  }''').replace('fclose(f);return','fclose(f);fclose(b);return')
with open('tracer.c','x') as f:f.write(s)
