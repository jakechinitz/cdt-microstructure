#include "tracehop.h"
static void pack(FILE *f){
 fwrite(&N4,4,1,f);
 for(int j=0;j<N4;j++){
  int *p=C[alive[j]];fwrite(p,4,5,f);
  for(int k=0;k<5;k++)for(int l=k+1;l<5;l++)fputc(raw(p[k],p[l])+1,f);
 }
}
int main(int argc,char **argv){
 if(argc<7)return 20;
 TG=atoi(argv[1]);int start=atoi(argv[2]),rng=atoi(argv[3]),sw=atoi(argv[4]),rate=atoi(argv[5]);char file[256];sprintf(file,"%s_events.bin",argv[6]); FILE *b=fopen(file,"wbx");if(!b)return 91;
 s_[0]^=rng*0x9e3779b97f4a7c15ULL;probe_rng=rng;
 K0=log(4.);K4=.8;EPS=.0005;for(int i=0;i<99;i++)R();init();
 if(argc>7)reload(argv[7]);else if(start)seed(start);else{
  int a=TG<=1024?4:8,b=TG<=2048?8:16;product(a,b,TG/(4*a*b));
 }
 for(int i=0;i<N4;i++){int g[5];if(!signs(C[alive[i]],g)||!touched(&C[alive[i]],1))return 21;}
 puts("sweep,N4,N0,peak,peak2,top,share,density,concentration,distance,accepted,seconds,edge_in,tri_in,tet_in,simp_in,edge_out,tri_out,tet_out,simp_out,m24,m42,m33,relabel");
 long long count=0;observe(0,0);
 sprintf(file,"%s_log.csv",argv[6]); FILE*f=fopen(file,"wx");if(!f)return 50;
 fprintf(f,"sweep,split,merge,tries_split,tries_merge,coin_split,coin_merge,s2,s3,s4,t2,t3,t4\n");
 for(int t=1;t<=sw;t++){
  for(int i=0;i<TG;i++){
   int branch=RI(12);
   if(!branch)count+=tent_step();
   else if(branch==1){if(rate&&hop_step()){
   count++;int p[5]={t,i,lastHop.a.x,lastHop.a.y,lastHop.a.spatial};
   fwrite(p,4,5,b);fwrite(&lastHop,sizeof(Hop),1,b);fwrite(&acceptedA,8,1,b);pack(b);
  }}
   else count+=step();
  }
  if(t%20==0){
   observe(t,count);
   fprintf(f,"%d,%lld,%lld,%lld,%lld,%lld,%lld,%lld,%lld,%lld,%lld,%lld,%lld\n",t,splitn,mergen,attempt[1],attempt[0],legalcoin[1],legalcoin[0],taken[1][2],taken[1][3],taken[1][4],taken[0][2],taken[0][3],taken[0][4]);fflush(f);
  }
  if(t%(sw/10)==0){
   sprintf(file,"%s_%d.txt",argv[6],t);dump(file);
  }
 }
 fclose(f);fclose(b);return 0;
}
