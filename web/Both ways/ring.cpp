// births only, exact: state = (N, last w ticks yes/no); finished bit is turned into the new one by a rotation
#include <bits/stdc++.h>
using namespace std;typedef complex<double> C;typedef double R;
R IH(R x){if(x<=0)return 0;if(x>=3)return 1;R s=x*x*x;if(x>1)s-=3*pow(x-1,3);if(x>2)s+=3*pow(x-2,3);return s/6;}
int main(int c,char**a){int w=atoi(a[1]);R H=atof(a[2]),n0=atof(a[3]),f0=atof(a[4]),th=atof(a[5]);int T=atoi(a[6]);R k=c>7?atof(a[7]):.0459,sg=c>8?atof(a[8]):2.5;bool nolam=c>9;const R d=1.4548,dt=1/3.;
 R lam=nolam?0:3*k*H*H;int B=1<<w,NN=(int)(T*0.62+30);R r0=f0*H*n0*dt;R cs=cos(th),sn=sin(th);
 // starting phase per birth p0 so that the free step gives rate r0 : v=1/2+phi', branch +
 auto vel=[&](R p){R ph=acos(cs*cos(p/2));return .5+cs/2*sin(p/2)/sin(ph);};R lo=-M_PI+1e-9,hi=M_PI-1e-9;for(int i=0;i<80;i++){R m=(lo+hi)/2;(vel(m)<r0?lo:hi)=m;}R p0=(lo+hi)/2;r0=vel(p0);
 // U(p)=diag(1,e^{ip})R, eigenvector for e^{i(p/2+phi)}
 R ph=acos(cs*cos(p0/2));C ev=polar(1.,p0/2+ph);C x0=1,x1=(ev-cs)/(-sn);{R z=sqrt(1+norm(x1));x0/=z;x1/=z;} // cs*x0 - sn*x1 = ev x0
 vector<R> P(w+1),Q(w+1);for(int j=0;j<=w;j++)P[j]=IH(3.*j/w);
 // bit j (0 = newest, age 1 after the tick ... w-1 oldest, age w)
 vector<R> un(B),dl(B);for(int b=0;b<B;b++){R u=0,v=0;for(int j=0;j<w;j++)if(b>>j&1){u+=1-P[j+1];v+=P[j+1]-P[j];}un[b]=u;dl[b]=v;}
 vector<vector<C>> f(NN,vector<C>(B)),g=f;const int s0=12;
 for(int n=0;n<NN;n++){R e=exp(-(n-s0)*(n-s0)/4/sg/sg);if(e<1e-9)continue;for(int b=0;b<B;b++){C z=e;int q=0;for(int j=0;j<w;j++){if(b>>j&1){z*=x1;q++;}else z*=x0;}
   int N=n+q;if(N<NN)f[N][b]=z*polar(1.,-p0*N);}} // n = finished count
 R nr=0;for(auto&v:f)for(auto&z:v)nr+=norm(z);for(auto&v:f)for(auto&z:v)z/=sqrt(nr);
 R kin=0;printf("w %d H %.4f n0 %g start rate %.2f of Einstein | ",w,H,n0,r0/(H*n0*dt));vector<R> tt,LL,SD;R top=0;
 for(int t=0;t<=T;t++){R m=0,m2=0,tot=0;top=0;
  #pragma omp parallel for reduction(+:m,m2,tot)
  for(int n=0;n<NN;n++)for(int b=0;b<B;b++){R q=norm(f[n][b]);if(q<1e-30)continue;R L=n0+(n-s0)-un[b];m+=q*L;m2+=q*L*L;tot+=q;}
  for(int b=0;b<B;b++)top+=norm(f[NN-1][b])+norm(f[NN-2][b]);
  tt.push_back(t*dt);LL.push_back(m/tot);SD.push_back(sqrt(max(0.,m2/tot-m*m/tot/tot)));if(t==T||top>1e-6){printf("total %.12f ",tot);break;}
  int O=1<<(w-1);
  #pragma omp parallel for
  for(int n=0;n<NN;n++)for(int b=0;b<B;b++){int nb=b&1,old=b>>1;int N=n-nb;C z=0;if(N>=0){const C*q=f[N].data();z=nb?sn*q[old]+cs*q[old|O]:cs*q[old]-sn*q[old|O];}
    R L=n0+(n-s0)-un[b],v=dl[b]/dt;R La=d*(L-dl[b]/2);g[n][b]=z*polar(1.,-(3*k*La*d*d*v*v+lam*La*La*La)*dt);}
  swap(f,g);}
 // Einstein from the measured start: u=L^1.5, u''=(9/4)H^2u, start slope from the mean over the first w ticks
 int i0=w;R L0=LL[i0],s1=(LL[i0+w/2]-LL[i0-w/2])/(w*dt);R u0=pow(L0,1.5),up=1.5*sqrt(L0)*s1,h=nolam?1e-9:1.5*H;printf("| time, size, spread, Einstein:");int K=tt.size()-1;
 for(int q=0;q<=7;q++){int i=i0+(K-i0)*q/7;R t=tt[i]-tt[i0],E=pow(max(1e-9,u0*cosh(h*t)+up*sinh(h*t)/h),2/3.);printf(" [%.0f %.1f %.1f %.1f]",t,LL[i],SD[i],E);}
 printf(" | rate/H:");for(int q=1;q<=6;q++){int i=i0+(K-i0)*q/7,z=min(w/2,K-i);printf(" %.2f",(log(LL[i+z])-log(LL[i-z]))/(2*z*dt)/H);}puts("");}
