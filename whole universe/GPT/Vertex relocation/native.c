#define main sampler_main
#include "../Contact bridge/scan_kernel.h"
#include "length.h"
#undef main
static u64 draw;
static int origin2(void){draw=draw*6364136223846793005ULL+1442695040888963407ULL;return (int)(((draw>>32)*N4)>>32);}
static void measure2(int sw,long long accepted){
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
static int trade(int *face,int k,int mark0,int forced,int label){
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
static int block(int v,int u,int sign){
 static int parent[MV],stamp[MV],gen;static int B[1024][5];
 np=0;na[2]++;
 int n=sn[v];if(!n||n>1024)return 0;
 int a=raw(v,u);if(a&&a!=sign)return 0;
 int b=a?0:sign;
 if(++gen==2000000000){memset(stamp,0,sizeof stamp);gen=1;}
 for(int i=0;i<n;i++){
  int *p=C[st[v][i]],t[4],m=0;
  for(int j=0;j<5;j++)if(p[j]!=v){
   t[m++]=p[j];if(stamp[p[j]]!=gen){stamp[p[j]]=gen;parent[p[j]]=p[j];}
  }
  int head[2]={-1,-1};
  for(int j=0;j<4;j++){
   int s=0;for(int r=0;r<4&&!s;r++)if(j!=r)s=raw(t[r],t[j]);
   if(!s)continue;
   int l=s>0,x=t[j];while(parent[x]!=x)x=parent[x];
   if(head[l]<0)head[l]=x;
   else{int y=head[l];while(parent[y]!=y)y=parent[y];parent[x]=y;}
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
 if(touched(B,sizeB)&&testweight(B,sizeB)){commit_weight();LA=nz;stats_(2);return 1;}
 for(int i=0;i<nz;i++){int q=pe[i][1];fnd(key(pe[i],2))->l=v<q?a:-a;}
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

// Common parent on two tick levels. F is a mixed tetrahedral wall.
// With x on level 0 and y on level 1, all signs are determined.
typedef struct { int x,y,f[4],bin; } Flip;
static int proper(Flip*p){
 int both=0;
 for(int i=0;i<4;i++){
    int u=p->f[i],a=raw(p->x,u),b=raw(u,p->y);
    if((a!=0&&a!=1)||b!=1-a)return 0;
    both|=1<<a;
    for(int j=0;j<i;j++)if(raw(p->f[j],u)!=a-raw(p->x,p->f[j]))return 0;
 }
 return both==3;
}
static int findSmall(int c,int skip,Flip*p){
 int n=0;
 for(int j=0;j<5;j++)if(j!=skip)p->f[n++]=C[c][j];
 H*h=fnd(key(p->f,4));assert(h&&h->c==2);
 int a=h->x^c,u=C[c][skip],v=-1;
 for(int j=0;j<5;j++)if(!has(c,C[a][j]))v=C[a][j];
 assert(v>=0);if(adj(u,v))return 0;
 p->bin=interval[c];if(interval[a]!=p->bin)return 0;
 int z=raw(u,p->f[0])+raw(p->f[0],v);
 if(abs(z)!=1)return 0;
 p->x=z>0?u:v;p->y=z>0?v:u;
 srt(p->f,4);return proper(p);
}
static int findBig(int x,int y,Flip*p){
 int t=raw(x,y);if(abs(t)!=1)return 0;
 p->x=t==1?x:y;p->y=t==1?y:x;
 int e[2]={x,y};H*h=fnd(key(e,2));if(h->c!=4)return 0;
 int o[4];assert(star(e,2,o,4)==4);
 p->bin=interval[o[0]];
 int n=0;
 for(int i=0;i<4;i++){
    if(interval[o[i]]!=p->bin)return 0;
    for(int j=0;j<5;j++){
       int v=C[o[i]][j];if(v==x||v==y)continue;
       int r=0;while(r<n&&p->f[r]!=v)r++;
       if(r==n){if(n==4)return 0;p->f[n++]=v;}
    }
 }
 if(n!=4||fnd(key(p->f,4)))return 0;
 srt(p->f,4);return proper(p);
}
static int flip(Flip p,int up){
 int pair[2][5],quad[4][5];
 for(int i=0;i<2;i++){memcpy(pair[i],p.f,16);pair[i][4]=i?p.y:p.x;}
 for(int i=0;i<4;i++){
    int n=2;quad[i][0]=p.x;quad[i][1]=p.y;
    for(int j=0;j<4;j++)if(j!=i)quad[i][n++]=p.f[j];
 }
 reset_();no=up?2:4;nn_=6-no;
 memcpy(old_,up?pair:quad,no*20);memcpy(nw,up?quad:pair,nn_*20);
 if(up){
    setp(p.x,p.y,1);pw[0]=WW(p.x,p.f[0])+WW(p.f[0],p.y);
 }
 int ok=doit(1.);np=0;
 // A failure rebuilds the parent patch in the last no slots.
 int k=ok?nn_:no;
 for(int i=N4-k;i<N4;i++)interval[alive[i]]=p.bin;
 return ok;
}
static int offered(Flip *p){
 for(int i=0;i<48;i++)if(findSmall(alive[RI(N4)],RI(5),p))return 1;
 return 0;
}
static long hits[8];static int binsT[BINS];
static int equalF(Flip a,Flip b){return !memcmp(&a,&b,sizeof(Flip));}
static int countParent(Flip f){
 int t=0,s=0;Flip q;
 for(int i=0;i<N4;i++)for(int j=0;j<5;j++)if(findSmall(alive[i],j,&q)){s++;t+=equalF(q,f);}
 assert(t==2&&s%2==0);return s/2;
}
static void checkLabels(void){
 int bins[BINS],old[6000];
 for(int i=0;i<N4;i++)old[i]=interval[alive[i]];
 phaseR(bins);
 int shift=(BINS-old[0])%BINS;
 for(int i=0;i<N4;i++){
    int c=alive[i];assert(interval[c]==(old[i]+shift)%BINS);interval[c]=old[i];
 }
 for(int j=0;j<BINS;j++)assert(bins[(j+shift)%BINS]==binsT[j]);
 counts z=countpart(NULL,N4,1);assert(!memcmp(&z,&total,sizeof(z)));
}
static int transferT(int qa){
 int *p=C[alive[RI(N4)]],i=RI(5),j=RI(4);if(j>=i)j++;
 Flip a,b;hits[0]++;
 if(!findBig(p[i],p[j],&a))return 0;
 hits[1]++;
 u64 start[2],parent[2],end[2],check[2];counts orig=total;
 if(qa)digest(start);
 if(!flip(a,0)){hits[2]++;return 0;}
 hits[3]++;
 int H=0;
 if(qa){digest(parent);H=countParent(a);}
 int ok=offered(&b);
 if(ok)hits[4]++;
 if(ok&&a.bin!=b.bin){
    hits[5]++;
    if(flip(b,1)){
       hits[6]++;binsT[a.bin]-=2;binsT[b.bin]+=2;
       if(qa){
          digest(end);checkLabels();
          Flip r;assert(findBig(b.x,b.y,&r)&&equalF(r,b));assert(flip(b,0));digest(check);assert(!memcmp(check,parent,16));
          assert(countParent(b)==H);
          assert(flip(a,1));digest(check);assert(!memcmp(start,check,16)&&!memcmp(&orig,&total,sizeof(orig)));
          assert(flip(a,0));assert(flip(b,1));digest(check);assert(!memcmp(end,check,16));
          printf("Q,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",N4,N0,H,a.bin,b.bin,a.x,a.y,b.x,b.y,(int)hits[0],b.f[0],b.f[1],b.f[2],b.f[3]);
       }
       return 1;
    }else hits[7]++;
 }
 assert(flip(a,1));
 if(qa){digest(check);assert(!memcmp(start,check,16)&&!memcmp(&orig,&total,sizeof(orig)));}
 return 0;
}
#include "spatial.h"

#include "relocate.h"
#include "driver.h"
