#include <bits/stdc++.h>
using namespace std;int main(){setvbuf(stdout,0,_IOLBF,0);mt19937_64 g(1);uniform_real_distribution<double> U(0,1);exponential_distribution<double> E(1);
 for(int d=1;d<=3;d++)for(double lam:{0.,1e-4}){auto c=[&](double n){return pow(n,d)*exp(-lam*pow(n,3));};double a=0,s=0;for(int n=1;n<10;n++)a+=1/c(n);s=a;const int M=lam>0?60:150;for(int n=10;n<M;n++)s+=1/c(n);
  if(d==3&&lam>0){printf("(a) d=3 cost 1e-04: exact %.1e (not simulated)\n",a/s);continue;}int up=0,W=4000;for(int w=0;w<W;w++){int n=10;while(n>1&&n<M){double u=c(n),q=c(n-1);n+=U(g)<u/(u+q)?1:-1;}up+=n>=M;}
  printf("(a) d=%d cost %.0e: reached width %d before 1: %.3f, exact %.3f\n",d,lam,M,(double)up/W,a/s);}
 for(int rev=1;rev>=0;rev--)for(int n0:{10,20,40,80}){ // R: one way. time chosen so that the mean-field width doubles
  // S: dn/dt = 3 n^2 -> t = 1/(6 n0). R: dn/dt = n^3 -> t = 3/(8 n0^2)
  double T=rev?1/(6.*n0):3/(8.*n0*n0);int W=rev?(n0>40?400:1500):3000;vector<double> x;for(int w=0;w<W;w++){double t=0;double n=n0;while(n>1&&n<40.*n0){double u=n*n*n,q=rev?(n-1)*(n-1)*(n-1):0;t+=E(g)/(u+q);if(t>T)break;n+=U(g)<u/(u+q)?1:-1;}x.push_back(n);}
  sort(x.begin(),x.end());double md=x[W/2],lo=x[W*.16],hi=x[W*.84];printf("(b) %s start %3d: middle %.0f, two thirds between %.0f and %.0f, spread %.3f, spread x sqrt(start) %.2f\n",rev?"S both ways":"R one way  ",n0,md,lo,hi,(hi-lo)/2/md,(hi-lo)/2/md*sqrt(n0));}
}
