#include <bits/stdc++.h>
using namespace std;typedef complex<double> C;typedef double R;
int main(int c,char**a){R H=atof(a[1]);R n0=atof(a[2]),n1=atof(a[3]),w=atof(a[4]),eta=atof(a[5]),g=atof(a[6]);R dt=c>7?atof(a[7]):1/3.;R tick=dt;int MM=c>12?atoi(a[12]):1;dt/=MM;R fine=c>8?atof(a[8]):1;
 const R k=.0459,d=1.4548;C lam=3*k*H*H*C(1,-eta);C Hc=H*sqrt(C(1,-eta));R X=n1-n0;R phi=6*k*H*n1*n1*d*d*d;R pm=6*k*n1*d*d*d*(n1-n0+w*H*n1)/w;R dx=min(.12/phi,.35/pm)/fine,sg=.25/phi;
 int M=(int)((X+.4)/dx);R x0=-.2;int U1=c>9?atoi(a[9]):(int)(w*H*n1+.5);int N1=(int)(X+U1+.5),NN=N1+1;int u0=c>13?atoi(a[13]):0;R fa=c>10?atof(a[10]):.2,fb=c>11?atof(a[11]):.6;R q=exp(-dt/w);
 auto xi=[&](int i){return x0+i*dx;};
 typedef vector<C> V;vector<V> f[3],h[3];for(int s=0;s<3;s++){f[s].assign(NN,V(M));h[s].assign(NN,V(M));}
 for(int N=0;N<NN;N++){R win=N==u0;for(int i=0;i<M;i++)f[0][N][i]=win*exp(-xi(i)*xi(i)/2/sg/sg);}
 R ma=fa*X,mb=fb*X;C A=0,Ta=0,Tb=0,TT=0;R big=0;int id=(int)((X-x0)/dx+.5);R p=g*tick; // g births per link of time
 int t;R last=0;for(t=0;t<200000;t++){
  // births
  if(t%MM==0)for(int s=0;s<3;s++)for(int N=NN-1;N>=0;N--){R co=1;for(int b=1;b<=6&&N-b>=0;b++){co*=p/b;if(co<1e-13)break;C*o=f[s][N].data(),*q2=f[s][N-b].data();for(int i=0;i<M;i++)o[i]+=co*q2[i];}}
  R nor=0;
  #pragma omp parallel for reduction(+:nor)
  for(int N=0;N<NN;N++)for(int i=0;i<M;i++){R y=xi(i),x=N-(N-y)/q;C r[3]={0,0,0};
    // N - x can be negative at the start of small N: size then shrinks; such histories are left out
    R z=(x-x0)/dx;int j=(int)floor(z)-3;if(j>=0&&j+7<M&&N>=x){R e=z-j,W[8];
      static const R D[8]={-5040,720,-240,144,-144,240,-720,5040};R pr=1;bool ex=false;int ei=0;for(int m=0;m<8;m++){if(fabs(e-m)<1e-12){ex=true;ei=m;}pr*=(e-m);}
      for(int m=0;m<8;m++)W[m]=ex?(m==ei):pr/(e-m)/D[m];
      for(int s=0;s<3;s++){const C*o=f[s][N].data()+j;C v=0;for(int m=0;m<8;m++)v+=W[m]*o[m];r[s]=v;}
      R L=d*(n0+(x+y)/2),v=d*(y-x)/dt;C ph=exp(C(0,-1)*(3*k*L*v*v*dt+lam*L*L*L*dt))/q;for(int s=0;s<3;s++)r[s]*=ph;
      if(x<ma&&y>=ma)r[1]+=((t+(ma-x)/(y-x))*dt)*r[0];if(x<mb&&y>=mb)r[2]+=((t+(mb-x)/(y-x))*dt)*r[0];}
    h[0][N][i]=r[0];h[1][N][i]=r[1];h[2][N][i]=r[2];nor+=norm(r[0]);}
  for(int s=0;s<3;s++)swap(f[s],h[s]);
  C z=0;{int N=N1;z+=f[0][N][id];Ta+=f[1][N][id];Tb+=f[2][N][id];}A+=z;TT+=z*(t+1.)*dt;big=max(big,abs(z));
  if(!(nor<1e200)){puts("blew up");return 1;} if(t%MM==0&&t>50&&t*dt>1.5*log(n1/n0)/H&&abs(z)<1e-9*abs(A))break;}
 R na=n0+ma,nb=n0+mb;C got=(Tb-Ta)/A,want=log(nb/na)/Hc;C ra=got/want;
 printf("H %.4f sizes %g-%g w %g U1 %d eta %.2f g %g | phase per tick %.2f, per birth %.0f, births per tick %.2f | time %.1f%+.1fi Einstein %.1f%+.1fi ratio %.3f%+.3fi MISS %.1f%% | cancelling %.0e, ticks %d\n",H,n0,n1,w,U1,eta,g,real(lam)*pow(d*(na+nb)/2,3)*tick,6*k*H*pow((na+nb)/2,2)*d*d*d,H*(na+nb)/2*tick,real(got),imag(got),real(want),imag(want),real(ra),imag(ra),100*abs(ra-1.),big/abs(A),t);}
