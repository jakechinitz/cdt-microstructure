#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef unsigned u;int X,Y,A;size_t M;double *r,*l,*g,*pw;u *N;
static u site(int x,int y){return ((x%X+X)%X)+X*((y%Y+Y)%Y);}
int dx[3]={1,0,-1},dy[3]={0,1,-1};
static void sub(double*f){for(int b=0;b<A;b++){size_t s=(size_t)1<<b;for(size_t i=0;i<M;i+=2*s)for(size_t j=i;j<i+s;j++)f[j+s]+=f[j];}}
static void sup(double*f){for(int b=0;b<A;b++){size_t s=(size_t)1<<b;for(size_t i=0;i<M;i+=2*s)for(size_t j=i;j<i+s;j++)f[j]+=f[j+s];}}
double lam(double z,int it,int both){double L=0,old=0;
  for(int k=0;k<=A;k++)pw[k]=pow(z,k);
  for(int t=0;t<it;t++){ // right vector
    for(size_t S=0;S<M;S++)g[S]=S?pw[__builtin_popcount(S)]*r[S]:0;sub(g);double m=0;for(size_t S=1;S<M;S++){r[S]=g[N[S]];if(r[S]>m)m=r[S];}
    for(size_t S=1;S<M;S++)r[S]/=m;L=m;if(fabs(L-old)<1e-7*L)break;old=L;}
  if(both){old=0;for(int t=0;t<it;t++){memset(g,0,M*8);for(size_t S=1;S<M;S++)g[N[S]]+=l[S];sup(g);double m=0;for(size_t S=1;S<M;S++){l[S]=pw[__builtin_popcount(S)]*g[S];m+=l[S];}for(size_t S=1;S<M;S++)l[S]/=m;if(fabs(m-old)<1e-7*m)break;old=m;}}
  return L;}
void rep(const char*nm,double z){double L=lam(z,400,1);double Z=0,n=0,n2=0;double *c=calloc(A+1,8),*q=calloc(A+1,8);
  for(size_t S=1;S<M;S++){double p=l[S]*r[S];int k=__builtin_popcount(S);Z+=p;n+=p*k;n2+=p*k*k;c[k]+=p*k;}
  // joint: site 0 filled next tick, earlier cell filled now (all sites alike by symmetry)
  for(size_t S=0;S<M;S++)g[S]=(S&1)?pw[__builtin_popcount(S)]*r[S]:0;sub(g);double e=0;
  for(size_t S=1;S<M;S++){double p=l[S]*g[N[S]]/L;int h=0;for(int d=0;d<3;d++)h+=(S>>site(-dx[d],-dy[d]))&1;e+=p*h;q[__builtin_popcount(S)]+=p*h*A;}
  printf("A=%d %s z=%.5f weight per tick %.6g | units %.3f (sd %.2f) filled %.3f | NEW PLACES PER UNIT %.4f | by size:",A,nm,z,L,n/Z,sqrt(n2/Z-n*n/Z/Z),n/Z/A,e*A/n);
  for(int k=1;k<=A;k+=(A>12?3:2))printf(" %d:%.2f",k,q[k]/c[k]);printf("\n");fflush(stdout);}
int main(int a,char**v){double z0=a>3?atof(v[3]):0;X=atoi(v[1]);Y=atoi(v[2]);A=X*Y;M=(size_t)1<<A;r=malloc(M*8);l=malloc(M*8);g=malloc(M*8);pw=malloc((A+1)*8);N=malloc(M*4);
  u nb[32];for(int y=0;y<Y;y++)for(int x=0;x<X;x++){u m=0;for(int d=0;d<3;d++)m|=1u<<site(x+dx[d],y+dy[d]);nb[site(x,y)]=m;}
  N[0]=0;for(size_t S=1;S<M;S++){N[S]=N[S&(S-1)]|nb[__builtin_ctz(S)];r[S]=l[S]=1;}
  if(z0>0){for(int i=3;i<a;i++)rep("scan",atof(v[i]));return 0;}
  double z=.1945,p=z,Lp=0;for(int i=0;i<4;i++){double L=lam(z,45,0);fprintf(stderr,"%f %f\n",z,L);double s=i?(log(L)-log(Lp))/(z-p):8;p=z;Lp=L;if(fabs(log(L))<1e-4)break;z-=log(L)/s;}
  rep("edge    ",z);return 0;}
