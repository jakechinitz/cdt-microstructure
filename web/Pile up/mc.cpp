#include <bits/stdc++.h>
using namespace std;typedef array<int,4> P;typedef double R;
const R q3=1/sqrt(3.);const R N3[4][3]={{q3,q3,q3},{q3,-q3,-q3},{-q3,q3,-q3},{-q3,-q3,q3}};
int Lz;vector<array<int8_t,4>> mv;
inline int md(int a){a%=Lz;return a<0?a+Lz:a;}
inline int id(const P&v){return ((md(v[0])*Lz+md(v[1]))*Lz+md(v[2]))*Lz+md(v[3]);}
inline P nx(const P&v,int k){P w=v;w[k]++;int g=mv[id(v)][k];if(g>=0)w[g]++;return w;}
typedef map<P,set<P>> F;
R sp2(const set<P>&S){R x[3]={0,0,0};for(auto&s:S)for(int f=0;f<4;f++)for(int d=0;d<3;d++)x[d]+=s[f]*N3[f][d];R n=S.size();return (x[0]*x[0]+x[1]*x[1]+x[2]*x[2])/n/n;}
R two(const P&a,const P&b){F fr;fr[a].insert(P{0,0,0,0});set<P> seen{a};for(int d=0;d<5;d++){F nw;for(auto&it:fr)for(int k=0;k<4;k++){auto put=[&](const P&y,int sg){if(seen.count(y))return;auto&t=nw[y];for(auto s:it.second){s[k]+=sg;t.insert(s);}};
   put(nx(it.first,k),1);for(int g=-1;g<4;g++)if(g!=k){P u=it.first;u[k]--;if(g>=0)u[g]--;if(mv[id(u)][k]==g)put(u,-1);}}
  auto f=nw.find(b);if(f!=nw.end())return sp2(f->second);for(auto&x:nw)seen.insert(x.first);fr.swap(nw);if(fr.size()>4000)break;}return -1;}
bool lens(const P&a,R*o){for(int s=0;s<16;s++)o[s]=-1;o[0]=0;F fr;fr[a].insert(P{0,0,0,0});set<P> seen{a};
 for(int d=0;d<4;d++){F nw;for(auto&it:fr)for(int k=0;k<4;k++){P y=nx(it.first,k);bool in=true;for(int f=0;f<4;f++)if(y[f]-a[f]>1)in=false;if(!in||seen.count(y))continue;auto&t=nw[y];for(auto s:it.second){s[k]++;t.insert(s);}}
  for(auto&x:nw){int m=0;for(int f=0;f<4;f++)if(x.first[f]-a[f])m|=1<<f;o[m]=sp2(x.second);seen.insert(x.first);}fr.swap(nw);}
 for(int s=1;s<16;s++)if(o[s]<0){P b=a;for(int f=0;f<4;f++)if(s>>f&1)b[f]++;o[s]=two(a,b);if(o[s]<0)return false;}return true;}
unordered_map<int,array<R,16>> LC;
bool pd(R g[4][4],bool lor){ // imaginary: positive definite ; real: one minus three plus
 R a[4][4];memcpy(a,g,sizeof a);int neg=0;R mn=1; // LDL with pivoting by symmetric elimination
 for(int c=0;c<4;c++){int p=c;for(int i=c;i<4;i++)if(fabs(a[i][i])>fabs(a[p][p]))p=i;if(p!=c){for(int j=0;j<4;j++)swap(a[c][j],a[p][j]);for(int j=0;j<4;j++)swap(a[j][c],a[j][p]);}
  if(fabs(a[c][c])<1e-6)return false;if(a[c][c]<0)neg++;for(int i=c+1;i<4;i++){R f=a[i][c]/a[c][c];for(int j=c;j<4;j++)a[i][j]-=f*a[c][j];}}
 return neg==(lor?1:0);}
bool okbase(const P&a,map<int,array<R,16>>&C){auto get=[&](const P&v)->array<R,16>&{int q=id(v);auto it=C.find(q);if(it!=C.end())return it->second;auto&r=C[q];if(!lens(v,r.data()))r[0]=-9;return r;};
 int o[4]={0,1,2,3};do{P v=a;P c[5];int m[5];c[0]=a;m[0]=0;for(int i=0;i<4;i++){v[o[i]]++;c[i+1]=v;m[i+1]=m[i]|1<<o[i];}
  R l[5][5];for(int i=0;i<4;i++){auto&t=get(c[i]);if(t[0]<0)return false;for(int k=i+1;k<5;k++)l[i][k]=l[k][i]=t[m[k]^m[i]];}
  for(int L=0;L<2;L++){R g[4][4];auto q=[&](int i,int k){if(i==k)return 0.;R t=(k-i)*(k-i)/9.;return l[i][k]+(L?-t:t);};for(int i=1;i<5;i++)for(int k=1;k<5;k++)g[i-1][k-1]=(q(0,i)+q(0,k)-q(i,k))/2;if(!pd(g,L))return false;}
 }while(next_permutation(o,o+4));return true;}
bool okaround(const P&v,int lo,int hi){map<int,array<R,16>> C;set<int> done;for(int a=lo;a<=hi;a++)for(int b=lo;b<=hi;b++)for(int c=lo;c<=hi;c++)for(int d=lo;d<=hi;d++){P u={v[0]+a,v[1]+b,v[2]+c,v[3]+d};int s=a+b+c+d;if(s<-7||s>1)continue;if(!done.insert(id(u)).second)continue;if(!okbase(u,C))return false;}return true;}
int main(int c,char**a){Lz=atoi(a[1]);R lim=atof(a[2]);mt19937 g(atoi(a[3]));int V=Lz*Lz*Lz*Lz;mv.assign(V,{-1,-1,-1,-1});printf("flat ok %d\n",okaround({0,0,0,0},-1,1));
 auto t0=chrono::steady_clock::now();auto T=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};long pr=0,on=0,acc=0,ref=0;R nxt=lim/8;
 while(T()<lim){P v;for(int f=0;f<4;f++)v[f]=g()%Lz;int k=g()%4,h=g()%3;if(h>=k)h++;auto&m=mv[id(v)][k];int old=m;if(old>=0&&old!=h)continue;pr++;m=old<0?h:-1;if(okaround(v,-3,0)){acc++;on+=old<0?1:-1;}else{m=old;ref++;}
  if(T()>nxt){printf("%.0fs tries per link-kind %.2f | links moved %.4f of all | refused %.3f\n",T(),pr/(12.*V),on/(4.*V),ref/(R)pr);fflush(stdout);nxt+=lim/8;pr+=0;ref=0;pr=pr;}}
 int bad=0;map<int,array<R,16>> C;for(int i=0;i<V;i++){P v={i/Lz/Lz/Lz,i/Lz/Lz%Lz,i/Lz%Lz,i%Lz};bad+=!okbase(v,C);}
 // line-up: same kind on the next event in the layer
 R same=0,n=0,rho=on/(12.*V);for(int i=0;i<V;i++){P v={i/Lz/Lz/Lz,i/Lz/Lz%Lz,i/Lz%Lz,i%Lz};for(int k=0;k<4;k++)if(mv[i][k]>=0)for(int f=0;f<4;f++)if(f!=k)for(int s:{-1,1}){P u=v;u[f]+=s;n++;same+=mv[id(u)][k]==mv[i][k];}}
 printf("final: links moved %.4f, events with an impossible piece %d of %d, neighbour in the layer moved alike %.4f against chance %.4f\n",on/(4.*V),bad,V,n?same/n:0,rho);
 // forward reach
 printf("events reached in r links, over flat: ");for(int r=2;r<=10;r+=2){R tot=0;for(int q=0;q<6;q++){P s;for(int f=0;f<4;f++)s[f]=g()%Lz;set<P> S{s},A{s};for(int d=0;d<r;d++){set<P> N;for(auto&x:S)for(int k=0;k<4;k++){P y=nx(x,k);if(A.insert(y).second)N.insert(y);}S.swap(N);}tot+=A.size()/6.;}R fl=1;for(int j=1;j<=4;j++)fl*=(r+j)/(R)j;printf("%d: %.3f  ",r,tot/fl);}puts("");}
