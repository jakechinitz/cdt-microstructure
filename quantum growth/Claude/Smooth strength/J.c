#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef unsigned u;int X,Y,A;size_t M;double *r,*l,*g,*g1,*g2,*pw;u *N;
static u site(int x,int y){return ((x%X+X)%X)+X*((y%Y+Y)%Y);}
int dx[3]={1,0,-1},dy[3]={0,1,-1};
static void sub(double*f){for(int b=0;b<A;b++){size_t s=(size_t)1<<b;for(size_t i=0;i<M;i+=2*s)for(size_t j=i;j<i+s;j++)f[j+s]+=f[j];}}
static void sup(double*f){for(int b=0;b<A;b++){size_t s=(size_t)1<<b;for(size_t i=0;i<M;i+=2*s)for(size_t j=i;j<i+s;j++)f[j]+=f[j+s];}}
#define PC __builtin_popcount
double lam(double z,int it,int both){double L=0,old=0;for(int k=0;k<=A;k++)pw[k]=pow(z,k);
  for(int t=0;t<it;t++){for(size_t S=0;S<M;S++)g[S]=S?pw[PC(S)]*r[S]:0;sub(g);double m=0;for(size_t S=1;S<M;S++){r[S]=g[N[S]];if(r[S]>m)m=r[S];}for(size_t S=1;S<M;S++)r[S]/=m;L=m;if(fabs(L-old)<1e-9*L)break;old=L;}
  if(both){old=0;for(int t=0;t<it;t++){memset(g,0,M*8);for(size_t S=1;S<M;S++)g[N[S]]+=l[S];sup(g);double m=0;for(size_t S=1;S<M;S++){l[S]=pw[PC(S)]*g[S];m+=l[S];}for(size_t S=1;S<M;S++)l[S]/=m;if(fabs(m-old)<1e-9*m)break;old=m;}}return L;}
void rep(const char*nm,double z){lam(z,300,1);
  // W0(S)=sum over earlier ticks that allow S, with |N|, |N|^2 moments. g(mask)=sum over later ticks inside mask
  double *w0=calloc(M,8);g1=calloc(M,8);g2=calloc(M,8);for(size_t S=1;S<M;S++){double k=PC(N[S]);w0[N[S]]+=l[S];g1[N[S]]+=l[S]*k;g2[N[S]]+=l[S]*k*k;}sup(w0);sup(g1);sup(g2);
  for(size_t S=0;S<M;S++)g[S]=S?pw[PC(S)]*r[S]:0;sub(g);
  double Nn[32]={0},E[32]={0},a1[32]={0},a2[32]={0},r1[32]={0},r2[32]={0};
  for(size_t S=1;S<M;S++){int k=PC(S);double R=g[N[S]];Nn[k]+=w0[S]*R;a1[k]+=(g1[S]-k*w0[S])*R;a2[k]+=(g2[S]-2*k*g1[S]+(double)k*k*w0[S])*R;
    u T[32];int c=0;for(u q=S;q;q&=q-1)T[c++]=N[S&~(q&-q)];double s1=0,s2=0;for(int i=0;i<c;i++){s1+=g[T[i]];for(int j=0;j<i;j++)s2+=2*g[T[i]&T[j]];}r1[k]+=w0[S]*s1;r2[k]+=w0[S]*(s1+s2);}
  double Z=0,m=0,v=0;for(int k=1;k<=A;k++){double p=Nn[k]*pw[k];Z+=p;m+=p*k;v+=p*k*k;}m/=Z;v=sqrt(v/Z-m*m);
  double J[33]={0};for(int k=1;k<A;k++)J[k]=a1[k]/sqrt(Nn[k]*Nn[k+1]);
  printf("A=%d %s z=%.4f units %.2f sd %.2f\n  n: J | zigzag%% | ways to add, scatter | ways to remove, scatter | check\n",A,nm,z,m,v);
  double zz=0;for(int k=1;k<A;k++){double d=(k>1&&k<A-1)?fabs(J[k+1]-2*J[k]+J[k-1])/(4*J[k])*100:NAN;double am=a1[k]/Nn[k],as=sqrt(fmax(0,a2[k]/Nn[k]-am*am)),rm=r1[k]/Nn[k],rs=sqrt(fmax(0,r2[k]/Nn[k]-rm*rm));
    if(fabs(k-m)<=2*v+.5||k<=2)printf("  %d: %.3f | %.2f | %.2f %.3f | %.2f %.3f | %.0e\n",k,J[k],d,am,as/am,rm,rs/rm,fabs(r1[k+1]/a1[k]-1));}
  fflush(stdout);free(w0);free(g1);free(g2);}
int main(int a,char**v){X=atoi(v[1]);Y=atoi(v[2]);A=X*Y;M=(size_t)1<<A;r=malloc(M*8);l=malloc(M*8);g=malloc(M*8);pw=malloc((A+1)*8);N=malloc(M*4);u nb[32];
  for(int y=0;y<Y;y++)for(int x=0;x<X;x++){u m=0;for(int d=0;d<3;d++)m|=1u<<site(x+dx[d],y+dy[d]);nb[site(x,y)]=m;}
  N[0]=0;for(size_t S=1;S<M;S++){N[S]=N[S&(S-1)]|nb[__builtin_ctz(S)];r[S]=l[S]=1;}
  rep("counting",1.);rep("middle",.25);
  double z=.193,p=z,Lp=0;for(int i=0;i<6;i++){double L=lam(z,60,0);double s=i?(log(L)-log(Lp))/(z-p):8;if(fabs(log(L))<1e-4)break;p=z;Lp=L;z-=log(L)/s;}rep("edge",z);return 0;}
