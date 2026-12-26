#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
int K,B;static int*id;long n=0;int*ka,*la,*u1,*u2;double*w1,*w2,*dg;
static double rnd(uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;x^=x>>31;return 2*(x>>11)*(1./9007199254740992.)-1;}
static int in(int k,int l){return k>=0&&l>=0&&k<K&&l<K&&(abs(k-l)<=B||(k<l?k:l)<=B/2);}
static void mul(const double*a,double*b,double c,double s){for(long i=0;i<n;i++){b[2*i]=(dg[i]-c)*a[2*i];b[2*i+1]=(dg[i]-c)*a[2*i+1];}
 for(long i=0;i<n;i++){long j=u1[i];double w=w1[i];b[2*i]-=w*a[2*j];b[2*i+1]-=w*a[2*j+1];b[2*j]-=w*a[2*i];b[2*j+1]-=w*a[2*i+1];j=u2[i];w=w2[i];b[2*i]-=w*a[2*j];b[2*i+1]-=w*a[2*j+1];b[2*j]-=w*a[2*i];b[2*j+1]-=w*a[2*i+1];}
 for(long i=0;i<2*n;i++)b[i]/=s;}
int main(int c_,char**v){K=atoi(v[1]);B=atoi(v[2]);double q=atof(v[3]),T=atof(v[4]),h=atof(v[5]);int fr=atoi(v[6]);double d=atof(v[7]),f[5];for(int i=0;i<5;i++)f[i]=atof(v[8+i]);
 id=malloc((size_t)K*K*4);for(int k=0;k<K;k++)for(int l=0;l<K;l++)id[(size_t)k*K+l]=in(k,l)?n++:-1;
 ka=malloc(n*4);la=malloc(n*4);u1=malloc(n*4);u2=malloc(n*4);w1=malloc(n*8);w2=malloc(n*8);dg=malloc(n*8);double mx=0;
 #define CL(m) ((m)<-2?0:(m)>2?4:(m)+2)
 for(int k=0;k<K;k++)for(int l=0;l<K;l++){long i=id[(size_t)k*K+l];if(i<0)continue;ka[i]=k;la[i]=l;int m=k-l;
  double a=fr?1+d*rnd(((uint64_t)fr<<40)^(i*2)):f[CL(m)],b=fr?1+d*rnd(((uint64_t)fr<<40)^(i*2+1)):f[CL(-m)];
  dg[i]=-((k+1)*a+(l+1)*b+(k?k*(fr?0:f[CL(m-1)]):0)+(l?l*(fr?0:f[CL(-m-1)]):0))+(2+q)*(k+l);
  if(in(k+1,l)){u1[i]=id[(size_t)(k+1)*K+l];w1[i]=(k+1)*a;}else{u1[i]=i;w1[i]=0;}if(in(k,l+1)){u2[i]=id[(size_t)k*K+l+1];w2[i]=(l+1)*b;}else{u2[i]=i;w2[i]=0;}double s=2*(w1[i]+w2[i])*1.02+3;if(s>mx)mx=s;}
 double lo=2*q*K-mx,hi=mx;/* Gershgorin tighter */ lo=0;hi=0;for(long i=0;i<n;i++){double r=2*(w1[i]+w2[i])+2;double kk=ka[i]>la[i]?ka[i]:la[i];r=2*1.3*(ka[i]+la[i]+2);if(!w1[i])r=2.6*(kk+2+ (ka[i]<la[i]?ka[i]:la[i]));if(dg[i]-r<lo)lo=dg[i]-r;if(dg[i]+r>hi)hi=dg[i]+r;}
 double c=(lo+hi)/2,s=(hi-lo)/2*1.01;double*x=calloc(2*n,8),*a=malloc(16*n),*b=malloc(16*n),*o=malloc(16*n),*t=malloc(16*n);x[0]=1;double R[4],mm=0,E=0,N=0;
 double st[4]={T-2*h,h,h,h};// times T-2h.. T+h
 for(int e=0;e<4;e++){double z=s*st[e];int KK=z+12*cbrt(z)+20;double*J=malloc((KK+2)*8);/* downward recursion */{double jp=0,jc=1e-300,sum=0;for(int k=KK+1+40;k>0;k--){double jm=2*k/z*jc-jp;jp=jc;jc=jm;if(k-1<=KK)J[k-1]=jc;if(((k-1)&1)==0)sum+=(k-1?2:1)*jc;if(fabs(jc)>1e200){jc*=1e-200;jp*=1e-200;sum*=1e-200;for(int i=k-1;i<=KK;i++)J[i]*=1e-200;}}for(int i=0;i<=KK;i++)J[i]/=sum;}
  memcpy(a,x,16*n);mul(a,b,c,s);for(long i=0;i<n;i++){o[2*i]=J[0]*a[2*i]+2*J[1]*b[2*i+1];o[2*i+1]=J[0]*a[2*i+1]-2*J[1]*b[2*i];}
  for(int k=2;k<=KK;k++){mul(b,t,c,s);double g=2*J[k];int m=k&3;if(m==0||m==2){if(m)g=-g;for(long i=0;i<2*n;i++){t[i]=2*t[i]-a[i];o[i]+=g*t[i];}}else{if(m==3)g=-g;for(long i=0;i<n;i++){t[2*i]=2*t[2*i]-a[2*i];t[2*i+1]=2*t[2*i+1]-a[2*i+1];o[2*i]+=g*t[2*i+1];o[2*i+1]-=g*t[2*i];}}double*q_=a;a=b;b=t;t=q_;}
  free(J);memcpy(x,o,16*n);N=mm=E=0;double ab=0;for(long i=0;i<n;i++){double p=x[2*i]*x[2*i]+x[2*i+1]*x[2*i+1];N+=p;mm+=p*(ka[i]+la[i]);ab+=p*abs(ka[i]-la[i]);if(!w1[i]||!w2[i]||ka[i]>.92*K||la[i]>.92*K)E+=p;}R[e]=mm;if(e==3)printf("rate %.4f size %.1f split %.2f lost %.1e norm %.1e\n",log((R[3]-R[2])/(R[1]-R[0]))/(2*h),mm,ab/mm,E,N-1);}
 return 0;}
