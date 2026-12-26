#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>
typedef double complex Z;int K;
int main(int a,char**v){double z=atof(v[1]),r=atof(v[2]);int mv=atoi(v[3]);K=atoi(v[4]);double dt=atof(v[5]);int n=a-6;double c=1,h=1/(c+z/2),w=2*sqrt(1-r*r),q=mv?2*(1-r):-2*r;
 Z*p=calloc(K+1,16),*m=calloc(K+1,16),*d=calloc(K+1,16),*x=calloc(K+1,16),*cp=calloc(K+1,16);double*J=calloc(K+1,8),*U=calloc(K+1,8),*G=calloc(K+1,8);p[0]=1;double t=0;
 int st=0;double prev=0,pt=0;for(int e=0;e<n;e++){double T=atof(v[6+e])/w;while(t<T-1e-12){double s=fmin(dt,T-t);memcpy(m,p,16*(K+1));
   for(int it=0;it<3;it++){double S=0;for(int k=K-1;k>=0;k--){G[k]=S;S+=creal(m[k]*conj(m[k]));}double C=0;
     for(int k=0;k<K;k++){J[k]=(k+1)*h*(c+z*G[k]);U[k]=q*k+z*C;C+=-h*(k+1)*2*creal(conj(m[k+1])*m[k]);if(mv)C-=h*(k+1)*creal(m[k]*conj(m[k]));
       if(mv){U[k]-=J[k]+(k?J[k-1]:0);/* neighbour going down k'->k'-1, needs my k > k'-1 */ C-=h*(k+1)*creal(m[k+1]*conj(m[k+1]));}}
     // (1+i s H/2) x = (1 - i s H/2) p
     Z g=I*s/2;for(int k=0;k<K;k++){Z Hp=U[k]*p[k];if(k)Hp-=J[k-1]*p[k-1];if(k<K-1)Hp-=J[k]*p[k+1];d[k]=p[k]-g*Hp;}
     Z b=1+g*U[0];cp[0]=-g*J[0]/b;d[0]/=b;for(int k=1;k<K;k++){Z lo=-g*J[k-1];Z den=1+g*U[k]-lo*cp[k-1];cp[k]=-g*J[k]/den;d[k]=(d[k]-lo*d[k-1])/den;}
     x[K-1]=d[K-1];for(int k=K-2;k>=0;k--)x[k]=d[k]-cp[k]*x[k+1];for(int k=0;k<K;k++)m[k]=(it<2)?(x[k]+p[k])/2:x[k];}
   memcpy(p,m,16*(K+1));t+=s;}
  double M=0,N=0,D=0,F=0,E=0;for(int k=0;k<K;k++){double P=creal(p[k]*conj(p[k]));M+=P*k;N+=P;F+=P;if(k>.9*K)E+=P;D+=2*F*(1-F);}
  printf("%s: %.3f split %.3f",v[6+e],M,D/2/M);if(e)printf(" rate/even %.3f",log(M/prev)/(T-pt)/w);printf(" | ");if(e==n-1)printf("lost %.0e norm %.0e\n",E,N-1);prev=M;pt=T;}
 return 0;}
