#include <stdio.h>
typedef unsigned long long tick_t;
static tick_t tick(void){return __builtin_ia32_rdtsc();}
typedef struct {int i;tick_t t;} Meter;
static tick_t exclusive[80],alltime[80],calls[80]; static tick_t lasttick;static int prev[100],cur,depth;
static Meter enter_prof(int i){
 tick_t t=tick();exclusive[cur]+=t-lasttick;lasttick=t;prev[depth++]=cur;cur=i+1;calls[cur]++;return (Meter){cur,t};
}
static void leave_prof(Meter *a){
 tick_t t=tick();exclusive[cur]+=t-lasttick;lasttick=t;alltime[cur]+=t-a->t;cur=prev[--depth];
}
#define PROF(i) Meter meter __attribute__((cleanup(leave_prof)))=enter_prof(i)
static void report_prof(void){
 const char*names[]={"sweepR","batch","choices","change","cone","touched","addc","delc","star","signs","before","testweight","doit","transferT","transferS","phaseR","measure2","block","trade","tent_step","step","digest","contactC","plan_joinC","plan_splitC","only","countpart","link_ok","intersectionC","split_","merge_","sphere_"};
 tick_t total=0;for(int i=1;i<80;i++)total+=exclusive[i];
 for(int i=1;i<80;i++)if(calls[i])fprintf(stderr,"%6.2f %6.2f %10llu %s\n",100.*exclusive[i]/total,100.*alltime[i]/total,calls[i],names[i-1]);
}
#define main sampler_main
#include "../Contact bridge/scan_kernel.h"
#include "length.h"
#undef main
static u64 draw;
static int origin2(void){draw=draw*6364136223846793005ULL+1442695040888963407ULL;return (int)(((draw>>32)*N4)>>32);}
static void measure2(int sw,long long accepted){ PROF(16);
 static int links[MC][5],dist[MC],queue[MC];int peak=0,top=-1;double sum=0,h=0;
 if(strictPeriod&&!wit_ok())exit(12);lengths(sw);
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

#include <assert.h>
#undef assert
#define assert(x) do{if(!(x)){fprintf(stderr,"check failed %s:%d %s\n",__FILE__,__LINE__,#x);exit(41);}}while(0)
// nonintegrable triangles in at least one face of a piece
static int mismatch(int *p){
 for(int i=1;i<5;i++)for(int j=i+1;j<5;j++)if(d(p[0],p[i])+d(p[i],p[j])!=d(p[0],p[j]))return 1;
 return 0;
}
static int na[3],ny[3],changed[3],dn[3],dmax[3],D,LA,LB,FP[3],RP[3],sizeB;
static double ratio;
static void stats_(int kind){
 ny[kind]++;changed[kind]+=D!=0;dn[kind]+=abs(D);
 if(abs(D)>dmax[kind])dmax[kind]=abs(D);
}
static int opposite(int*face,int k,int*o,int count,int *vv,int *deg,int l[5][5]){
 int n=0;
 for(int a=0;a<count;a++){
  int b[3],m=0;
  for(int i=0;i<5;i++){
   int u=C[o[a]][i],s=0;for(int j=0;j<k;j++)s|=u==face[j];if(s)continue;
   int t=0;while(t<n&&vv[t]!=u)t++;
   if(t==n){if(n==5)return 0;vv[n++]=u;}
   deg[t]++;for(int j=0;j<m;j++)l[t][b[j]]=l[b[j]][t]=1;b[m++]=t;
  }
 }
 return n;
}
// k=3: F has four-cycle link, pick one of two diagonals via its endpoint.
// k=2: F has bipyramid link with two poles. Its equator is unique.
static int trade(int *face,int k,int mark0,int forced,int label){ PROF(18);
 int forward=k==3,kind=!forward,expect=forward?4:6,abc[3],xy[2],pole[2];
 int o[6],vv[5],deg[5]={0},l[5][5]={0};
 np=no=nn_=0;na[kind]++;
 H *h=fnd(key(face,k));if(!h||h->c!=expect||star(face,k,o,expect)!=expect)return 0;
 int n=opposite(face,k,o,expect,vv,deg,l);
 if(forward){
  if(n!=4)return 0;
  int r=0;while(r<n&&vv[r]!=mark0)r++;if(r==n)return 0;
  int b=0,c=0;for(int i=0;i<4;i++){
   if(deg[i]!=2)return 0;
   if(l[r][i])pole[b++]=vv[i];else xy[c++]=vv[i];
  }
  if(b!=2||c!=2||adj(xy[0],xy[1]))return 0;
  memcpy(abc,face,12);
 }else{
  if(n!=5)return 0;
  int b=0,c=0;for(int i=0;i<5;i++){
   if(deg[i]==3&&b<2)pole[b++]=vv[i];
   else if(deg[i]==4&&c<3)abc[c++]=vv[i];else return 0;
  }
  if(b!=2||c!=3||fnd(key(abc,3)))return 0;
  for(int i=0;i<5;i++)for(int j=0;j<i;j++)if(l[i][j]!=(deg[i]!=3||deg[j]!=3))return 0;
  memcpy(xy,face,8);
 }
 for(int i=0;i<expect;i++)memcpy(old_[no++],C[o[i]],20);
 for(int i=0;i<2;i++){
  if(forward)for(int j=0;j<3;j++){
   int p[5]={xy[0],xy[1],abc[j],abc[(j+1)%3],pole[i]};memcpy(nw[nn_++],p,20);
  }else for(int j=0;j<2;j++){
   int p[5]={abc[0],abc[1],abc[2],xy[j],pole[i]};memcpy(nw[nn_++],p,20);
  }
 }
 int x=xy[0],y=xy[1];D=0;
 for(int i=0;i<no;i++)D-=mismatch(old_[i]);
 int nL=nval(forward?nw:old_,6,x,y);if(!nL)return 0;
 memcpy(FP,abc,12);memcpy(RP,xy,8);
 if(forward){
  int lab=forced?label:VLs[RI(nL)],found=0;
  for(int i=0;i<nL;i++)found|=lab==VLs[i];if(!found)return 0;
  setp(x,y,lab);pw[0]=WW(x,abc[0])+WW(abc[0],y);
 }
 LA=forward?d(x,y):raw(x,y);LB=nL;
 for(int i=0;i<nn_;i++)D+=mismatch(nw[i]);
 int delta=nn_-no;
 ratio=dW(0,delta)*N4/(N4+delta)*(forward?3.*nL:1./(3.*nL));
 // The only new edge is xy in the forward direction. Check shortcuts from x.
 gmode=forward?-1:1;gvertex=x;
 int ok=doit(forced?1.:ratio);gmode=0;np=0;
 if(ok)stats_(kind);return ok;
}
// Given v and a neighbour u, change the entire same-side equivalence class.
// Membership depends only on the tetrahedra opposite v, never on a spoke.
static int block(int v,int u,int sign){ PROF(17);
 static int parent[MV],stamp[MV],gen;static int B[1024][5];
 np=0;na[2]++;
 int n=sn[v];if(!n||n>1024)return 0;
 int a=raw(v,u);if(a&&a!=sign)return 0;
 int b=a?0:sign;
 if(++gen==2000000000){memset(stamp,0,sizeof stamp);gen=1;}
// The two nonempty sides in the opposite tetrahedron are the two
// equivalence classes to unite. If one is missing there are no unions.
 for(int i=0;i<n;i++){
   int c=st[v][i];const int *p=C[c];
   unsigned bit=1u<<where_in(p,v), b=parts(c);
   unsigned lo=b&31&~bit,hi=(b>>5)&~bit;
   for(int j=0;j<5;j++){
     int z=p[j];
     if(stamp[z]!=gen){stamp[z]=gen;parent[z]=z;}
   }
   if(!lo||!hi)continue;
   for(int side=0;side<2;side++){
     unsigned bits=side?hi:lo;
     if(!(bits&(bits-1)))continue;
     int y=p[__builtin_ctz(bits)];while(parent[y]!=y)y=parent[y];
     for(bits&=bits-1;bits;bits&=bits-1){
       int z=p[__builtin_ctz(bits)];while(parent[z]!=z)z=parent[z];
       parent[z]=y;
     }
   }
 }

 int root=u;while(parent[root]!=root)root=parent[root];
 int g[5];D=sizeB=0;
 for(int i=0;i<n;i++){
  int *p=C[st[v][i]],used=0;
  for(int j=0;j<5;j++)if(p[j]!=v){
   int x=p[j];while(parent[x]!=x)x=parent[x];
   if(x==root){
    if(raw(v,p[j])!=a)return 0;
    used=1;if(stamp[p[j]]==gen){stamp[p[j]]=0;setp(v,p[j],b);}
   }
  }
  if(used)memcpy(B[sizeB++],p,20);
 }
 if(!np||!sizeB)return 0;
 for(int i=0;i<sizeB;i++){if(!signs(B[i],g))return 0;D+=mismatch(B[i]);}
 int nz=np;np=0;before(B,sizeB);
 for(int i=0;i<sizeB;i++)D-=mismatch(B[i]);
 for(int i=0;i<nz;i++){int q=pe[i][1];fnd(key(pe[i],2))->l=v<q?b:-b;}
 for(int z=0;z<n;z++)groups[st[v][z]]=0;
 if(touched(B,sizeB)&&testweight(B,sizeB)){commit_weight();LA=nz;stats_(2);return 1;}
 for(int i=0;i<nz;i++){int q=pe[i][1];fnd(key(pe[i],2))->l=v<q?a:-a;}for(int z=0;z<n;z++)groups[st[v][z]]=0;
 return 0;
}
static int extra(int which){
 int *p=C[alive[RI(N4)]],q[5];memcpy(q,p,20);
 for(int i=4;i>0;i--){int j=RI(i+1),v=q[i];q[i]=q[j];q[j]=v;}
 int ok=which==1?trade(q,2+RI(2),q[3],0,0):block(q[0],q[1],RI(2)?1:-1);
 np=0;return ok;
}

#include "start.h"
#include "../Contact bridge/bridge.h"
#include "../Contact bridge/audit.h"
#include "batch.h"
#include "exchange.h"

#include "moveK.h"
