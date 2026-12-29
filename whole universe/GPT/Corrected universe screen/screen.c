#define TESTMAIN
#include "../Causal sampler audit/u_checked.c"
#include <time.h>
static void pool(void){
 nv=0;for(int i=MV-1;i>=0;i--)if(!sn[i])vfre[nv++]=i;
}
static void product(int a,int b,int nt){
 int w=a+b;
 for(int t=0;t<nt;t++)for(int i=0;i<a;i++)for(int j=0;j<b;j++){
  int s[4]={i,(i+1)%a,a+j,a+(j+1)%b};srt(s,4);
  for(int k=0;k<4;k++){
   int v[5],p=0;
   for(int h=0;h<=k;h++)v[p++]=w*t+s[h];
   for(int h=k;h<4;h++)v[p++]=w*((t+1)%nt)+s[h];
   np=0;for(int h=0;h<5;h++)for(int l=h+1;l<5;l++)setp(v[h],v[l],v[h]/w==v[l]/w?0:1);
   addc(v);np=0;
  }
 }
 pool();
}
static void reload(const char*fn){
 FILE *fp=fopen(fn,"r");if(!fp)exit(8);
 int p[5],d_;
 while(fscanf(fp,"%d",p)==1){
  for(int i=1;i<5;i++)if(fscanf(fp,"%d",p+i)!=1)exit(10);
  np=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){if(fscanf(fp,"%d",&d_)!=1)exit(11);setp(p[i],p[j],d_);}
  addc(p);np=0;
 }
 fclose(fp);pool();
}
static u64 probe_rng=0;
static int origin(void){probe_rng=probe_rng*6364136223846793005ULL+1442695040888963407ULL;return (int)(((probe_rng>>32)*N4)>>32);}
static void observe(int sw,long long accepted){
 static int links[MC][5],dist[MC],q[MC];int peak=0,peak2=0,top=-1;double sum=0,h=0;
 for(int i=0;i<MV;i++){
  h+=(double)sn[i]*sn[i];
  if(sn[i]>peak){peak2=peak;peak=sn[i];top=i;}else if(sn[i]>peak2)peak2=sn[i];
 }
 for(int i=0;i<N4;i++)for(int j=0;j<5;j++){
  int v[4],k=0,c=alive[i];for(int g=0;g<5;g++)if(g!=j)v[k++]=C[c][g];
  H *e=fnd(key(v,4));if(!e||e->c!=2)exit(12);links[i][j]=apos[c^e->x];
 }
 int draws=32;
 for(int i=0;i<draws;i++){
  memset(dist,255,4*N4);int src=origin();dist[src]=0;q[0]=src;int t=1;
  for(int j=0;j<t;j++){
   int c=q[j];sum+=dist[c];
   for(int l=0;l<5;l++){int a=links[c][l];if(dist[a]<0){dist[a]=1+dist[c];q[t++]=a;}}
  }
  if(t!=N4)exit(13);
 }
 printf("%d,%d,%d,%d,%d,%d,%.9f,%.9f,%.9f,%.9f,%lld,%.3f",sw,N4,N0,peak,peak2,top,(double)peak/N4,(double)N0/N4,h/(25.*N4*N4),sum/draws/(N4-1),accepted,(double)clock()/CLOCKS_PER_SEC);
 for(int k=2;k<=14;k++)if(k!=6)printf(",%ld",ac[k]);
 puts("");fflush(stdout);
}
int main(int argc,char **argv){
 if(argc<7)return 20;
 TG=atoi(argv[1]);int start=atoi(argv[2]),rng=atoi(argv[3]),sw=atoi(argv[4]);
 s_[0]^=rng*0x9e3779b97f4a7c15ULL; probe_rng=rng;
 K0=log(4.);K4=.8;EPS=.0005;for(int i=0;i<99;i++)R();init();
 if(argc>7)reload(argv[7]);else if(start)seed(start);else{
  int a=TG<=1024?4:8,b=TG<=2048?8:16;
  product(a,b,TG/(4*a*b));
 }
 for(int i=0;i<N4;i++){int g[5];if(!signs(C[alive[i]],g)||!touched(&C[alive[i]],1)){fprintf(stderr,"invalid initial star %d\n",i);return 21;}}
 puts("sweep,N4,N0,peak,peak2,top,share,density,concentration,distance,accepted,seconds,edge_in,tri_in,tet_in,simp_in,edge_out,tri_out,tet_out,simp_out,m24,m42,m33,relabel");
 long long count=0;observe(0,0);
 for(int t=1;t<=sw;t++){
  for(int i=0;i<TG;i++)count+=step();
  if(t%20==0)observe(t,count);
  if(t==sw/2)dump(argv[6]);
 }
 dump(argv[5]);return 0;
}
