#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
typedef double R;int L,n;size_t M,st[5];float *w[4];R *dg;
static double rnd(uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;x^=x>>31;return 2*(x>>11)*(1./9007199254740992.)-1;}
static void mul(const R*a,R*b,double c,double s){ // b=(H-c)/s a, a has re,im
  for(size_t i=0;i<M;i++){b[2*i]=(dg[i]-c)*a[2*i];b[2*i+1]=(dg[i]-c)*a[2*i+1];}
  for(int l=0;l<L;l++){size_t S=st[l];float*W=w[l];for(size_t i=0;i+S<M;i++){R v=W[i];b[2*i]-=v*a[2*(i+S)];b[2*i+1]-=v*a[2*(i+S)+1];b[2*(i+S)]-=v*a[2*i];b[2*(i+S)+1]-=v*a[2*i+1];}}
  for(size_t i=0;i<2*M;i++)b[i]/=s;}
int main(int ac,char**av){L=atoi(av[1]);n=atoi(av[2]);double q=atof(av[3]),d=atof(av[4]);int seed=atoi(av[5]);double cmax=atof(av[6]);int ns=atoi(av[7]);
  st[0]=1;for(int l=0;l<L;l++)st[l+1]=st[l]*n;M=st[L];dg=malloc(M*8);for(int l=0;l<L;l++)w[l]=malloc(M*4);
  for(size_t i=0;i<M;i++){double t=0;for(int l=0;l<L;l++){int k=i/st[l]%n;t+=k;w[l][i]=k<n-1?(k+1)*(1+d*rnd(((uint64_t)seed<<48)^(i*5+l))):0;}dg[i]=q*t;}
  double r=L*n*(2*(1+d)),lo=q*L*n-r,hi=r;double c=(lo+hi)/2,s=(hi-lo)/2*1.02,om=sqrt(4-q*q),dt=cmax/om/ns,z=s*dt;int K=z+12*cbrt(z)+20;
  double *J=malloc((K+30)*8);for(int k=0;k<=K;k++)J[k]=jn(k,z);
  R*x=calloc(2*M,8),*a=malloc(16*M),*b=malloc(16*M),*o=malloc(16*M);x[0]=1;
  printf("L=%d d=%.1f seed %d:",L,d,seed);
  for(int e=1;e<=ns;e++){memcpy(a,x,16*M);mul(a,b,c,s);for(size_t i=0;i<M;i++){o[2*i]=J[0]*a[2*i]+2*J[1]*b[2*i+1];o[2*i+1]=J[0]*a[2*i+1]-2*J[1]*b[2*i];}
    R*t=malloc(16*M);for(int k=2;k<=K;k++){mul(b,t,c,s);for(size_t i=0;i<2*M;i++)t[i]=2*t[i]-a[i];R*u=a;a=b;b=t;t=u;double f=2*J[k];int m=k&3; // (-i)^k
      if(m==0)for(size_t i=0;i<2*M;i++)o[i]+=f*b[i];else if(m==2)for(size_t i=0;i<2*M;i++)o[i]-=f*b[i];
      else{double g=m==1?f:-f;for(size_t i=0;i<M;i++){o[2*i]+=g*b[2*i+1];o[2*i+1]-=g*b[2*i];}}}
    free(t);memcpy(x,o,16*M);double N=0,A=0,E=0;for(size_t i=0;i<M;i++){double p=x[2*i]*x[2*i]+x[2*i+1]*x[2*i+1];N+=p;A+=p*dg[i]/q;for(int l=0;l<L;l++)if((int)(i/st[l]%n)>=n*9/10){E+=p;break;}}
    double ev=4/(om*om)*pow(sinh(om*dt*e/2),2);printf(" | wt %.1f %.2f/%.2f=%.2f",om*dt*e,A/L,ev,A/L/ev);if(e==ns)printf(" | total-1 %.0e top %.0e",N-1,E);fflush(stdout);}
  printf("\n");return 0;}
