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
static int transferT(int qa){ PROF(13);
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
#include "longrun_k.h"
