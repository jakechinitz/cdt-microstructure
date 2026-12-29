#define main unused_main
#include "../Time circle moves/audit.c"
#undef main
// move.h already included by audit.c. Include the trade logic alone.
#include "logic.h"
static int seen[2][5],tried,trace;
static double err;
static void probe(PathMark a){
 tried++;np=0;
 if(!trade(&a,1,0)){if(tried%100==0)check();return;}
 double h=lastA;int k=a.k;
 if(!seen[a.spatial][k]&&trace){
  char p[120];sprintf(p,"trace%d_%d_%d.txt",trace,a.spatial,k);dump(p);
  fprintf(stderr,"%d,%d,%d,%d,%d,%d,%d,%d,%.14g\n",trace,a.spatial,k,a.x,a.y,a.b,a.hS,a.hT,h);
 }
 seen[a.spatial][k]++;
 PathMark b=a;b.spatial=!a.spatial;
 if(!trade(&b,1,0)){fprintf(stderr,"missing inverse %d %d %d %d\n",a.spatial,a.x,a.y,k);exit(18);}
 if(b.b!=a.b||a.x!=b.x||memcmp(a.f,b.f,4*k))exit(19);
 err=fmax(err,fabs(h*lastA-1));check();
}
int main(int argc,char**argv){
 init();K0=log(4);K4=.8;EPS=.0005;reload(argv[1]);TG=512;n=N4;n0=N0;
 trace=atoi(argv[2]);if(n>12000)return 2;
 for(int i=0;i<n;i++){
  int *p=C[alive[i]],l=0;memcpy(original[i],p,20);
  for(int j=0;j<5;j++)for(int k=j+1;k<5;k++)sg[i][l++]=raw(p[j],p[k]);
 }
 for(int y=0;y<MV;y++)if(sn[y])for(int k=2;k<=4;k++){
  int f[4];
  if(recover(y,k,f))for(int j=0;j<k;j++)for(int m=-1;m<=1;m+=2)
   probe((PathMark){.spatial=1,.x=f[j],.k=k,.y=y,.sign=m});
  int x=only(y,-1);if(x<0||only(x,1)!=y)continue;
  reset_();if(!merge_(x,1))continue;
  int sign=lastNeutral==1?-1:1;
  PathMark a={.x=x,.y=y,.k=k,.sign=sign,.cost=lastCut};
  PathMark choices[400];int size=0;
  if(sn[x]<CAP)for(int i=0;i<sn[x];i++){
   int c=st[x][i],p[4],l=0;
   for(int j=0;j<5;j++)if(C[c][j]!=x)p[l++]=C[c][j];
   for(int m=1;m<16;m++)if(__builtin_popcount(m)==k-1){
    a.f[0]=x;int z=1,ids[CAP];
    for(int j=0;j<4;j++)if(m>>j&1)a.f[z++]=p[j];
    if(!space_(a.f,k))continue;
    int sz=star(a.f,k,ids,CAP);if(sz>CAP||sz*(k-1)!=a.cost)continue;
    int first=c;for(int j=0;j<sz;j++)if(ids[j]<first)first=ids[j];
    if(first==c){srt(a.f,k);if(size==400)exit(22);choices[size++]=a;}
   }
  }
  restore(&a);check();
  for(int b=0;b<size;b++)probe(choices[b]);
 }
 check();printf("%d,%d,%d,%d,%d,%d,%d,%d,%d,%.5g\n",trace,n,tried,seen[1][2],seen[1][3],seen[1][4],seen[0][2],seen[0][3],seen[0][4],err);
 return err>1e-11;
}
