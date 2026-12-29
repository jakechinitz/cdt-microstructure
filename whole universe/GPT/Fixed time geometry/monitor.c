#define main sampler_main
#include "../Local time trades/k_guard.c"
#undef main
static u64 draw;
static int origin2(void){draw=draw*6364136223846793005ULL+1442695040888963407ULL;return (int)(((draw>>32)*N4)>>32);}
static void measure2(int sw,long long accepted){
 static int links[MC][5],dist[MC],queue[MC];int peak=0,top=-1;double sum=0,h=0;
 if(!wit_ok())exit(12);
 for(int i=0;i<MV;i++){
  h+=(double)sn[i]*sn[i];
  if(sn[i]>peak){peak=sn[i];top=i;}
 }
 int bad=0;
 for(int i=0;i<N4;i++){
  int c=alive[i],*p=C[c];int g[5];if(!signs(p,g))exit(15);
  int z[5]={0};for(int j=1;j<5;j++)z[j]=WW(p[0],p[j]);
  for(int j=0;j<5;j++){
   int v[4],k=0;for(int b=0;b<5;b++)if(b!=j)v[k++]=p[b];
   H*e=fnd(key(v,4));if(!e||e->c!=2)exit(13);links[i][j]=apos[c^e->x];
   for(int b=j+1;b<5;b++)if(z[b]-z[j]!=WW(p[j],p[b]))exit(16);
  }
  int anybad=0;for(int j=1;j<5;j++)for(int b=j+1;b<5;b++)
      anybad|=raw(p[0],p[j])+raw(p[j],p[b])!=raw(p[0],p[b]);bad+=anybad;
 }
 int count=32;
 for(int i=0;i<count;i++){
  memset(dist,255,4*N4);int src=origin2();dist[src]=0;queue[0]=src;int t=1;
  for(int j=0;j<t;j++){
   int c=queue[j];sum+=dist[c];
   for(int l=0;l<5;l++){int a=links[c][l];if(dist[a]<0){dist[a]=1+dist[c];queue[t++]=a;}}
  }
  if(t!=N4)exit(14);
 }
 printf("%d,%d,%d,%d,%d,%.9f,%.9f,%.9f,%.9f,%.9f,%lld,%lld,%lld,%ld,%ld,%ld,%ld\n",sw,N4,N0,peak,top,(double)peak/N4,(double)N0/N4,h/(25.*N4*N4),sum/count/(N4-1),(double)bad/N4,accepted,splitn,mergen,ub,um,otherLong,otherShort);
 fflush(stdout);
}
static void save2(char*name,int s){
 char file[256];sprintf(file,"%s_%d.txt",name,s);dump(file);
 sprintf(file,"%s_%d.wind",name,s);FILE*f=fopen(file,"wx");if(!f)exit(21);
 for(int i=0;i<N4;i++){
  int *p=C[alive[i]];fprintf(f,"%d %d %d %d\n",WW(p[0],p[1]),WW(p[0],p[2]),WW(p[0],p[3]),WW(p[0],p[4]));
 }
 fclose(f);
}
int main(int argc,char **argv){
 if(argc!=8)return 20;
 FIX=10;TG=atoi(argv[1]);int p=atoi(argv[2]),rng=atoi(argv[3]),sw=atoi(argv[4]),pre=atoi(argv[5]),period=atoi(argv[6]);
 s_[0]^=rng*0x9e3779b97f4a7c15ULL;draw=rng;
 EPS=.0005;for(int j=0;j<99;j++)R();init();seed(FIX,p);
 if(!has_loop())return 29;
 K0=3.2;K4=1.1;
 for(int i=0;i<pre;i++)for(int j=0;j<TG;j++)step();
 K0=log(4.);K4=.8;long long acc=0;
 puts("sweep,N4,N0,peak,top,share,density,concentration,distance,noninteger,accepted,splits,merges,sreject,mreject,ordinary_long,ordinary_short");
 measure2(0,0);save2(argv[7],0);
 for(int i=1;i<=sw;i++){
  for(int j=0;j<TG;j++)acc+=any();
  if(i%20==0)measure2(i,acc);
  if(i%period==0)save2(argv[7],i);
 }
 return 0;
}
