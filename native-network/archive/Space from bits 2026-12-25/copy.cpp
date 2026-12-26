#include <bits/stdc++.h>
using namespace std;typedef unsigned long long u64;
static u64 xs=88172645463325252ULL;static inline u64 r64(){xs^=xs<<13;xs^=xs>>7;xs^=xs<<17;return xs;}static inline double U(){return (r64()>>11)*0x1p-53;}static int R(int n){return U()*n;}
static int m;static vector<signed char> X;static int C2[80],C3[80],C4[80];
static inline int id(int a,int b,int c,int d){return a+C2[b]+C3[c]+C4[d];} // a<b<c<d
static inline int chi(int a,int b,int c,int d){int s=1;
#define S(x,y) if(x>y){swap(x,y);s=-s;}
 S(a,b)S(c,d)S(a,c)S(b,d)S(b,c) return s*X[id(a,b,c,d)];}
// may the sign of B be reversed? three-term rules on the six pairs of B
static int can(const int*B){static const int pr[6][4]={{0,1,2,3},{0,2,1,3},{0,3,1,2},{1,2,0,3},{1,3,0,2},{2,3,0,1}};int o[80],k=0;for(int e=0;e<m;e++)if(e!=B[0]&&e!=B[1]&&e!=B[2]&&e!=B[3])o[k++]=e;
 for(int q=0;q<6;q++){int a=B[pr[q][0]],b=B[pr[q][1]],c=B[pr[q][2]],d=B[pr[q][3]];int s=-chi(a,b,c,d);static int ce[80],de[80];for(int i=0;i<k;i++){ce[i]=chi(a,b,c,o[i]);de[i]=chi(a,b,d,o[i]);}
  // terms: s*chi(ab ef), -ce*df, cf*de must not all have one sign
  for(int i=0;i<k;i++)for(int j=i+1;j<k;j++){int t2=-ce[i]*de[j],t3=ce[j]*de[i];if(t2==t3&&s*chi(a,b,o[i],o[j])==t2)return 0;}}return 1;}
static int allok(){for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int c=0;c<m;c++)if(c!=a&&c!=b)for(int d=c+1;d<m;d++)if(d!=a&&d!=b)for(int e=d+1;e<m;e++)if(e!=a&&e!=b)for(int f=e+1;f<m;f++)if(f!=a&&f!=b){int t1=chi(a,b,c,d)*chi(a,b,e,f),t2=-chi(a,b,c,e)*chi(a,b,d,f),t3=chi(a,b,c,f)*chi(a,b,d,e);if(t1==t2&&t2==t3)return 0;}return 1;}
static double gauss(){return sqrt(-2*log(U()+1e-300))*cos(2*M_PI*U());}
static double det(double*v[4]){double a[4][4],d=1;for(int i=0;i<4;i++)for(int j=0;j<4;j++)a[i][j]=v[i][j];for(int i=0;i<4;i++){int p=i;for(int r=i;r<4;r++)if(fabs(a[r][i])>fabs(a[p][i]))p=r;if(p!=i){d=-d;for(int j=0;j<4;j++)swap(a[p][j],a[i][j]);}d*=a[i][i];for(int r=i+1;r<4;r++){double f=a[r][i]/a[i][i];for(int j=i;j<4;j++)a[r][j]-=f*a[i][j];}}return d;}
static vector<u64> cells(){unordered_set<u64> H;H.reserve(m*m*m);for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int c=b+1;c<m;c++){u64 w=0;for(int e=0;e<m;e++)if(e!=a&&e!=b&&e!=c&&chi(a,b,c,e)>0)w|=1ULL<<e;u64 full=(m==64)?~0ULL:((1ULL<<m)-1),q=(1ULL<<a)|(1ULL<<b)|(1ULL<<c);for(int s=0;s<2;s++){u64 z=s?(full&~w&~q):w;for(int k=0;k<8;k++)H.insert(z|(k&1?1ULL<<a:0)|(k&2?1ULL<<b:0)|(k&4?1ULL<<c:0));}}return vector<u64>(H.begin(),H.end());}
static double F3(double t){return (2*t-sin(2*t))/(2*M_PI);}
struct Res{double N,D,miss,spread,worst,deg,degsd;};
static Res measure(){auto V=cells();int N=V.size();vector<double>h(m+1,0);double q1=0,q2=0,mn=1,mx=0,D=0,dg=0,dg2=0;int S=min(N,400);int r0=m/4;for(int k=0;k<S;k++){u64 c=V[S==N?k:R(N)];vector<int>g(m+1,0);for(u64 z:V)g[__builtin_popcountll(z^c)]++;double cum=0;for(int r=0;r<=m;r++){h[r]+=g[r]/(double)N/S;D+=r*(double)g[r]/N/S;}for(int r=0;r<=r0;r++)cum+=g[r]/(double)N;q1+=cum/S;q2+=cum*cum/S;dg+=g[1]/(double)S;dg2+=g[1]*(double)g[1]/S;}
 double cum=0,miss=0;for(int r=0;r<m;r++){cum+=h[r];double t=M_PI*(r+.5)/m;miss+=fabs(cum-F3(t))/m;}return {(double)N,D,miss,sqrt(max(0.,q2-q1*q1))/q1,0,dg,sqrt(max(0.,dg2-dg*dg))};}

// copy bit j: new last bit p follows j; where both appear use the ordered list of others to decide
static void copybit(int j){int p=m;vector<int> ord;for(int i=0;i<m;i++)if(i!=j)ord.push_back(i);for(int i=ord.size()-1;i>0;i--)swap(ord[i],ord[R(i+1)]);vector<int> sg(m);for(int&x:sg)x=U()<.5?1:-1;
  vector<signed char> Y(C4[m+1]);copy(X.begin(),X.end(),Y.begin());
  for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int c=b+1;c<m;c++){int s;if(a!=j&&b!=j&&c!=j)s=chi(a,b,c,j);else{s=0;for(int k:ord)if(k!=a&&k!=b&&k!=c){s=sg[k]*chi(a,b,c,k);break;}if(!s)s=1;}Y[id(a,b,c,p)]=s;}
  X.swap(Y);m++;}
int main(int c,char**v){double hh=atof(v[1]),f=atof(v[2]);int top=atoi(v[3]);xs^=atoll(v[4])*0x9E3779B97F4A7C15ULL;for(int i=0;i<20;i++)r64();for(int i=0;i<80;i++){C2[i]=i*(i-1)/2;C3[i]=i*(i-1)*(i-2)/6;C4[i]=(long)i*(i-1)*(i-2)*(i-3)/24;}
 m=4;X.assign(1,1);int t=0;vector<u64> mk;int m0=0,t0=0;vector<int> d0;vector<array<int,2>>pr_;double lost=0;vector<pair<int,double>> track;
 while(m<top){t++;int now=m;for(int j=0;j<now&&m<top;j++)if(U()<hh){copybit(j);for(auto&z:mk)if(z>>j&1)z|=1ULL<<(m-1);}
  long n=f*C4[m];for(long i=0;i<n;i++){int B[4];for(int k=0;k<4;k++){do{B[k]=R(m);for(int q=0;q<k;q++)if(B[q]==B[k])B[k]=-1;}while(B[k]<0);}sort(B,B+4);if(can(B))X[id(B[0],B[1],B[2],B[3])]*=-1;}
  track.push_back({t,(double)m});
  if(!mk.empty()){auto V=cells();unordered_set<u64>H(V.begin(),V.end());for(auto&z:mk)if(!H.count(z)){u64 best=0;int bd=99;for(u64 y:V){int d=__builtin_popcountll(y^z);if(d<bd){bd=d;best=y;}}z=best;lost+=bd;}}
  if(mk.empty()&&m>=12){auto V=cells();for(int i=0;i<60;i++)mk.push_back(V[R(V.size())]);m0=m;t0=t;for(int i=0;i<60;i++)for(int k=i+1;k<60;k++){pr_.push_back({i,k});d0.push_back(__builtin_popcountll(mk[i]^mk[k]));}}}
 if(m<=14)printf("rules %d\n",allok());Res r=measure();
 // growth rates
 double sx=0,sy=0,sxx=0,sxy=0,k=0;for(auto&q:track)if(q.second>=8){double x=q.first,y=log(q.second);sx+=x;sy+=y;sxx+=x*x;sxy+=x*y;k++;}double rate=(k*sxy-sx*sy)/(k*sxx-sx*sx);
 double a=0,b=0,sd=0;int L=d0.size();map<int,array<double,3>>G;for(int i=0;i<L;i++){double d=__builtin_popcountll(mk[pr_[i][0]]^mk[pr_[i][1]]);a+=d*d0[i];b+=d0[i]*(double)d0[i];auto&g=G[d0[i]];g[0]++;g[1]+=d;g[2]+=d*d;}
 double M=m-1;printf("h %.2f f %g | ticks %d m %d cells %.0f law %.0f | rate of m %.3f | from ball: miss %.4f spread %.3f neighbours %.2f+-%.2f | m grew %.2f times, distances %.2f times | by first distance:",hh,f,t,m,r.N,2*(1+M+M*(M-1)/2+M*(M-1)*(M-2)/6),rate,r.miss,r.spread,r.deg,r.degsd,m/(double)m0,a/b);for(auto&g:G)if(g.second[0]>=40)printf(" %d:%.2f",g.first,g.second[1]/g.second[0]/g.first);puts("");}
