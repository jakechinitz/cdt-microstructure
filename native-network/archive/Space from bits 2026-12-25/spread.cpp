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

int main(int c,char**v){m=atoi(v[1]);xs^=atoll(v[2])*0x9E3779B97F4A7C15ULL;for(int i=0;i<20;i++)r64();for(int i=0;i<80;i++){C2[i]=i*(i-1)/2;C3[i]=i*(i-1)*(i-2)/6;C4[i]=(long)i*(i-1)*(i-2)*(i-3)/24;}X.assign(C4[m],1);int rad=atoi(v[3]),D=atoi(v[4]);
 vector<array<double,4>>g(m);for(auto&a:g)for(double&x:a)x=gauss();for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int c=b+1;c<m;c++)for(int d=c+1;d<m;d++){double*w[4]={g[a].data(),g[b].data(),g[c].data(),g[d].data()};X[id(a,b,c,d)]=det(w)>0?1:-1;}
 auto V=cells();int N=V.size();unordered_map<u64,int>H;H.reserve(2*N);for(int i=0;i<N;i++)H[V[i]]=i;vector<vector<int>>nb(N);for(int i=0;i<N;i++)for(int e=0;e<m;e++){auto it=H.find(V[i]^(1ULL<<e));if(it!=H.end())nb[i].push_back(it->second);}

 auto run=[&](int rad,int k){vector<double>s(m+1,0),n(m+1,0);double Nb=0;for(int z=0;z<150;z++){int o=R(N);u64 com=0;for(int i=0;i<N;i++)if(__builtin_popcountll(V[i]^V[o])<=rad)com|=V[i]^V[o];vector<int>b;for(int e=0;e<m;e++)if(com>>e&1)b.push_back(e);Nb+=b.size()/150.;if((int)b.size()<k){z--;continue;}for(int i=b.size()-1;i>0;i--)swap(b[i],b[R(i+1)]);u64 c=0;for(int i=0;i<k;i++)c|=1ULL<<b[i];
   for(int i=0;i<N;i+=3){int d=__builtin_popcountll(V[i]^V[o]);if(d<8||d>20)continue;int q=0;for(int y:nb[i])q+=__builtin_popcountll((V[i]^V[y])&c);s[d]+=q;n[d]+=nb[i].size();}}
  printf("ball %d (bits through it %.1f), committed %d: share x sin at r 8 12 16 20:",rad,Nb,k);double a=0;for(int d=8;d<=20;d++){double x=s[d]/n[d]*sin(M_PI*d/m)*m/M_PI;a+=x/13;if(d%4==0)printf(" %.3f",x);}printf(" | mean %.3f steps, per bit %.4f\n",a,a/k);};
 for(int r=1;r<=5;r++)run(r,5);for(int k:{5,10,20})run(4,k);}
