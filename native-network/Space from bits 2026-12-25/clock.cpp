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

 // per-step extra time of a D-step passage through cells near distance r, for three rules; light = tangential long path pieces, clock = there and back over L steps
 int LL1=atoi(v[5]),LL2=atoi(v[6]);map<int,array<double,8>>T;for(int k=0;k<50;k++){int o=R(N);u64 com=0;for(int i=0;i<N;i++)if(__builtin_popcountll(V[i]^V[o])<=rad)com|=V[i]^V[o];vector<double>cost(N);for(int i=0;i<N;i++){int s=0;for(int y:nb[i])s+=__builtin_popcountll((V[i]^V[y])&com);double q=1-s/(double)nb[i].size();cost[i]=q>0?1/q:50;}
  auto go=[&](int P,int L,int Q,double*out){unordered_map<int,int>ds;vector<int>ord{P};ds[P]=0;for(size_t h=0;h<ord.size();h++){int x=ord[h];if(ds[x]==L)continue;for(int y:nb[x])if(!ds.count(y)&&__builtin_popcountll(V[y]^V[Q])<__builtin_popcountll(V[x]^V[Q])){ds[y]=ds[x]+1;ord.push_back(y);}}unordered_map<int,array<double,4>>b;b[P]={0,0,0,1};for(int x:ord){auto&bx=b[x];double av=bx[1]/bx[3];for(int y:nb[x])if(ds.count(y)&&ds[y]==ds[x]+1){auto it=b.find(y);if(it==b.end())b[y]={bx[0]+cost[x],av+cost[x],bx[2]+cost[x],1};else{it->second[0]=min(it->second[0],bx[0]+cost[x]);it->second[1]+=av+cost[x];it->second[2]=max(it->second[2],bx[2]+cost[x]);it->second[3]++;}}}auto&e=b[Q];out[0]=e[0];out[1]=e[1]/e[3];out[2]=e[2];};
  for(int z=0;z<400;z++){int P=R(N);int r=__builtin_popcountll(V[P]^V[o]);if(r<rad+3||r>16)continue;for(int L:{LL1,LL2}){int Q=P;u64 far=V[R(N)];for(int s=0;s<L;s++){vector<int>c2;for(int y:nb[Q])if(__builtin_popcountll(V[y]^V[P])==s+1&&abs(__builtin_popcountll(V[y]^V[o])-r)<=1)c2.push_back(y);if(c2.empty()){Q=-1;break;}int bst=c2[0];for(int y:c2)if(__builtin_popcountll(V[y]^far)<__builtin_popcountll(V[bst]^far))bst=y;Q=bst;}if(Q<0)continue;double u[3],w[3];go(P,L,Q,u);go(Q,L,P,w);auto&t=T[r/3*3];int j=L==LL1?0:4;for(int q=0;q<3;q++)t[j+q]+=(u[q]+w[q])/(2*L)-1;t[j+3]++;}}}
 printf("ball %d | distance: clock(first avg last) light(first avg last) ratio\n",rad);for(auto&x:T){auto&t=x.second;printf(" %d-%d:",x.first,x.first+2);for(int j:{0,4})for(int q=0;q<3;q++)printf(" %.3f",t[j+q]/t[j+3]);for(int q=0;q<3;q++)printf(" [%.2f]",t[4+q]/t[7]/(t[q]/t[3]));puts("");}
 // directions of committed links
 double A1[70]={0},B1[70]={0},A2[70]={0},B2[70]={0},AA=0;for(int k=0;k<60;k++){int o=R(N);u64 com=0;for(int i=0;i<N;i++)if(__builtin_popcountll(V[i]^V[o])<=rad)com|=V[i]^V[o];AA+=__builtin_popcountll(com)/60.;for(int i=0;i<N;i+=2){int r=__builtin_popcountll(V[i]^V[o]);if(r>20||r<rad+2)continue;for(int e=0;e<m;e++)if(H.count(V[i]^(1ULL<<e))){ // direction of the link: how much the sheet points at the matter: compare farthest cell? use share of ball cells... classify by how the sheet distance to o
     // a sheet far from o crosses the line of sight; a sheet near o contains it. use first distance at which the bit differs from o
     int dd=99;static int minb[64];if(i<2&&e==0){}(void)dd;}}}
 (void)A1;(void)B1;(void)A2;(void)B2;}
