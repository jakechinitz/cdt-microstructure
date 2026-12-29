#define main oldmain
#include "tracer.c"
#undef main
static void unpack(FILE *in){
 while(N4)delc(alive[N4-1]);
 int n;if(fread(&n,4,1,in)!=1)exit(13);
 for(int i=0;i<n;i++){
  int p[5];if(fread(p,4,5,in)!=5)exit(14);
  np=0;
  for(int a=0;a<5;a++)for(int b=a+1;b<5;b++){
   int v=fgetc(in)-1;if(v< -1||v>1)exit(15);
   setp(p[a],p[b],v);
  }
  addc(p);
 }
 np=0;pool();
}
int main(int argc,char**argv){
 init();TG=512;EPS=.0005;K0=log(4);K4=.8;
 FILE*in=fopen(argv[1],"rb"),*out=fopen(argv[2],"wbx");if(!in||!out)return 11;
 int p[5],idx=0;double h,err=0;
 while(fread(p,4,5,in)==5){
  Hop t;if(fread(&t,sizeof(Hop),1,in)!=1||fread(&h,8,1,in)!=1)return 12;
  unpack(in);fwrite(p,4,5,out);fwrite(&t.w,4,1,out);fwrite(&h,8,1,out);pack(out);
  int n=N4,m=N0;int x=t.a.x,y=t.a.y;
  t.a.spatial=!t.a.spatial;
  if(!hop(&t,1,0)||t.a.x!=x||t.a.y!=y||n!=N4||m!=N0)return 20;
  err=fmax(err,fabs(h*lastA-1.));pack(out);
  t.a.spatial=!t.a.spatial;if(!hop(&t,1,0)||t.a.x!=x||t.a.y!=y)return 21;
  pack(out);idx++;
 }
 fclose(in);fclose(out);printf("count=%d error=%.5g\n",idx,err);return err>1e-10;
}
