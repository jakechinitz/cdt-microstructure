#include <bits/stdc++.h>
using namespace std;typedef unsigned long long u64;
static u64 xs=88172645463325252ULL;static inline u64 r64(){xs^=xs<<13;xs^=xs>>7;xs^=xs<<17;return xs;}static inline double U(){return (r64()>>11)*0x1p-53;}static int R(int n){return U()*n;}
static int m,K;static vector<signed char> X;static long Cb[80][8];
static inline long id(const int*a){long s=0;for(int i=0;i<K;i++)s+=Cb[a[i]][i+1];return s;}
static inline int chi(const int*b){int a[8],s=1;for(int i=0;i<K;i++){int v=b[i],j=i-1;while(j>=0&&a[j]>v){a[j+1]=a[j];j--;s=-s;}a[j+1]=v;}return s*X[id(a)];}
static int can(const int*B){int o[80],k=0;for(int e=0;e<m;e++){int in=0;for(int i=0;i<K;i++)in|=B[i]==e;if(!in)o[k++]=e;}
 for(int p=0;p<K;p++)for(int q=p+1;q<K;q++){int w[8],l=0;for(int i=0;i<K;i++)if(i!=p&&i!=q)w[l++]=B[i];int c=B[p],d=B[q];w[K-2]=c;w[K-1]=d;int s=-chi(w);int ce[80],de[80];for(int i=0;i<k;i++){w[K-2]=c;w[K-1]=o[i];ce[i]=chi(w);w[K-2]=d;de[i]=chi(w);}
  for(int i=0;i<k;i++)for(int j=i+1;j<k;j++){int t2=-ce[i]*de[j],t3=ce[j]*de[i];if(t2!=t3)continue;w[K-2]=o[i];w[K-1]=o[j];if(s*chi(w)==t2)return 0;}}return 1;}
static double gauss(){return sqrt(-2*log(U()+1e-300))*cos(2*M_PI*U());}
static double det(vector<vector<double>>a){double d=1;for(int i=0;i<K;i++){int p=i;for(int r=i;r<K;r++)if(fabs(a[r][i])>fabs(a[p][i]))p=r;if(p!=i){d=-d;swap(a[p],a[i]);}d*=a[i][i];for(int r=i+1;r<K;r++){double f=a[r][i]/a[i][i];for(int j=i;j<K;j++)a[r][j]-=f*a[i][j];}}return d;}
template<class F>static void subsets(int k,F f){vector<int>c(k);for(int i=0;i<k;i++)c[i]=i;while(1){f(c.data());int i=k-1;while(i>=0&&c[i]==m-k+i)i--;if(i<0)break;c[i]++;for(int j=i+1;j<k;j++)c[j]=c[j-1]+1;}}
static vector<u64> cells(){vector<u64> H;u64 full=(1ULL<<m)-1;subsets(K-1,[&](int*c){int w[8];u64 q=0,z=0;for(int i=0;i<K-1;i++){w[i]=c[i];q|=1ULL<<c[i];}for(int e=0;e<m;e++)if(!(q>>e&1)){w[K-1]=e;if(chi(w)>0)z|=1ULL<<e;}for(int k=0;k<(1<<(K-1));k++){u64 y=z;for(int i=0;i<K-1;i++)if(k>>i&1)y|=1ULL<<c[i];H.push_back(y);H.push_back(full&~y);}if(H.size()>40000000){sort(H.begin(),H.end());H.erase(unique(H.begin(),H.end()),H.end());}});sort(H.begin(),H.end());H.erase(unique(H.begin(),H.end()),H.end());return H;}
// relative L2 miss against A sin^p(pi t/m) smeared nothing; amplitude fixed by the total
static double missp(const vector<double>&g,double p){double S=0,T=0;vector<double>f(m+1);for(int t=0;t<=m;t++){f[t]=pow(sin(M_PI*t/m),p);S+=f[t];T+=g[t];}double a=0,b=0;for(int t=0;t<=m;t++){double x=f[t]*T/S;a+=(g[t]-x)*(g[t]-x);b+=g[t]*g[t];}return sqrt(a/b);}
static double missg(const vector<double>&g){double T=0;for(double x:g)T+=x;double best=9;for(double s=.05*m;s<.5*m;s*=1.01){double S=0,a=0,b=0;for(int t=0;t<=m;t++)S+=exp(-.5*pow((t-m/2.)/s,2));for(int t=0;t<=m;t++){double x=exp(-.5*pow((t-m/2.)/s,2))*T/S;a+=(g[t]-x)*(g[t]-x);b+=g[t]*g[t];}best=min(best,sqrt(a/b));}return best;}
int main(int c,char**v){K=atoi(v[1]);m=atoi(v[2]);int start=atoi(v[3]);double sw=atof(v[4]);xs^=atoll(v[5])*0x9E3779B97F4A7C15ULL;for(int i=0;i<20;i++)r64();int pc=atoi(v[6]);for(int i=0;i<80;i++){Cb[i][0]=1;for(int j=1;j<8;j++)Cb[i][j]=i?Cb[i-1][j]+Cb[i-1][j-1]:0;}X.assign(Cb[m][K],1);
 if(start==1){vector<vector<double>>g(m,vector<double>(K));for(auto&a:g)for(double&x:a)x=gauss();subsets(K,[&](int*b){vector<vector<double>>w;for(int i=0;i<K;i++)w.push_back(g[b[i]]);X[id(b)]=det(w)>0?1:-1;});}
 double law=0;for(int i=0;i<K;i++)law+=2*Cb[m-1][i];

 long n=sw*Cb[m][K];for(long i=0;i<n;i++){int B[8];for(int k=0;k<K;k++){int z;do{z=1;B[k]=R(m);for(int j=0;j<k;j++)if(B[j]==B[k])z=0;}while(!z);}sort(B,B+K);if(can(B))X[id(B)]*=-1;}

 auto V=cells();double one=0,nb=0,in=0,tot=0,near=0;vector<double>birth(m+1,0),vol(m+1,0);double src=0;for(int q=0;q<pc;q++){u64 o=V[R(V.size())];vector<int>T(V.size());for(size_t i=0;i<V.size();i++){T[i]=__builtin_popcountll(V[i]^o);vol[T[i]]++;}
  for(int e=0;e<m;e++){int t0=99,c=0;u64 b=0;for(size_t i=0;i<V.size();i++)if((V[i]^o)>>e&1){if(T[i]<t0){t0=T[i];c=0;}if(T[i]==t0){c++;b=V[i];}}nb++;one+=c==1;birth[t0]++;
   for(size_t i=0;i<V.size();i+=3)if((V[i]^o)>>e&1&&T[i]<=m/2){tot++;in+=__builtin_popcountll(V[i]^b)==T[i]-t0;near+=__builtin_popcountll(V[i]^b)<=T[i]-t0+2;}}}
 printf("m %d histories from %d beginnings: bits born at exactly one event %.3f | later events of the bit that descend from its birth %.3f (within one extra step %.3f)\n  births per tick:",m,pc,one/nb,in/tot,near/tot);for(int t=1;t<=m/2+1;t++)printf(" %.2f",birth[t]/pc);printf("\n  volume:");for(int t=0;t<=m/2+1;t++)printf(" %.0f",vol[t]/pc);puts("");}
