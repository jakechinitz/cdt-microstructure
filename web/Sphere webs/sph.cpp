// Four-link web simulation. See RULE.txt. g++ -O3 -march=native -o web web.cpp
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <map>
#include <array>
#include <random>
#include <string>
#include <cstring>
#include <ctime>
using namespace std;typedef unsigned long long u64;
struct P{int v[5];};
vector<P> pc;vector<vector<int>> st;vector<int> tick;int T_;unordered_map<u64,int> em;vector<int> eu,ev;vector<double> el;
mt19937_64 rg;vector<int> freeid;long nev=0;double U(){return uniform_real_distribution<double>(0,1)(rg);}double Nn(){static normal_distribution<double> d;return d(rg);}
u64 key(int a,int b){if(a>b)swap(a,b);return ((u64)a<<32)|(unsigned)b;}
int eid(int a,int b){auto i=em.find(key(a,b));return i==em.end()?-1:i->second;}
double L(int a,int b){return el[em[key(a,b)]];}
double area(double a,double b,double c){double x=2*(a*b+b*c+c*a)-a*a-b*b-c*c;return x<=0?0:.25*sqrt(x);}
// piece: from squared lengths l[i][j]: sum area*angle, volume. false if not a real shape
bool shape(const double l[5][5],double&f,double&V){
  double g[4][4],a[4][8];for(int i=0;i<4;i++)for(int j=0;j<4;j++)g[i][j]=(l[0][i+1]+l[0][j+1]-(i==j?0:l[i+1][j+1]))/2;
  // Cholesky for positivity and det
  double c[4][4]={{0}},det=1;for(int i=0;i<4;i++)for(int j=0;j<=i;j++){double s=g[i][j];for(int k=0;k<j;k++)s-=c[i][k]*c[j][k];if(i==j){if(s<=1e-9*g[i][i])return false;c[i][i]=sqrt(s);det*=s;}else c[i][j]=s/c[j][j];}
  double w[4][4]={{0}};for(int i=0;i<4;i++){w[i][i]=1/c[i][i];for(int j=0;j<i;j++){double s=0;for(int k=j;k<i;k++)s-=c[i][k]*w[k][j];w[i][j]=s/c[i][i];}}
  // rows of N*w^T : u_i vectors with U_ij = u_i.u_j
  double u[5][4];for(int k=0;k<4;k++){double s=0;for(int i=0;i<4;i++){u[i+1][k]=w[k][i];s+=w[k][i];}u[0][k]=-s;}
  double M[5][5];for(int i=0;i<5;i++)for(int j=i;j<5;j++){double s=0;for(int k=0;k<4;k++)s+=u[i][k]*u[j][k];M[i][j]=s;}
  f=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){double q=M[i][i]*M[j][j],x=-M[i][j]/sqrt(q),d=q-M[i][j]*M[i][j];if(d<=0)return false;f+=.5*sqrt(det*d)*acos(x);}
  V=sqrt(det)/24;return true;}
bool shapeP(const int*v,double&f,double&V,int ea=-1,int eb=-1,double le=0){double l[5][5];for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){double x;if((v[i]==ea&&v[j]==eb)||(v[i]==eb&&v[j]==ea))x=le;else x=L(v[i],v[j]);l[i][j]=l[j][i]=x;}return shape(l,f,V);}
bool hasv(const P&p,int x){for(int i=0;i<5;i++)if(p.v[i]==x)return true;return false;}
void rem(int id){for(int i=0;i<5;i++){auto&s=st[pc[id].v[i]];for(size_t k=0;k<s.size();k++)if(s[k]==id){s[k]=s.back();s.pop_back();break;}}}
void put(int id,const int*v){for(int i=0;i<5;i++){pc[id].v[i]=v[i];st[v[i]].push_back(id);}}
double S,Vt,V0,bta,pm,eps;bool causal=true,strict_=false;const double RL[5]={8/3.,10/9.,16/9.,2.,16/9.};long bads=0,badg=0;
// total
bool total(double&s,double&v){s=0;v=0;map<array<int,3>,int> h;for(auto&p:pc){double f,V;if(!shapeP(p.v,f,V))return false;s-=f;v+=V;int q[5];copy(p.v,p.v+5,q);sort(q,q+5);for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)for(int k=j+1;k<5;k++)h[{q[i],q[j],q[k]}]=1;}
  for(auto&t:h)s+=2*M_PI*area(L(t.first[0],t.first[1]),L(t.first[1],t.first[2]),L(t.first[0],t.first[2]));return true;}
int dt(int a,int b){int d=tick[b]-tick[a];d%=T_;if(d<0)d+=T_;if(2*d>T_)d-=T_;return d;}
double rl(int a,int b){int d=abs(dt(a,b));return d>4?-1:RL[d];}
bool okstrict(const int*v){int m=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){int d=abs(dt(v[i],v[j]));if(d==0||d>4)return false;}return true;}
// past and future of x: each connected, no holes
bool okpast(int x){static vector<int> nb;static vector<int> mark;static int stamp=0;if(mark.size()<tick.size())mark.assign(tick.size(),0),nb.assign(tick.size(),0);
  vector<int> vs;vector<array<int,4>> tt;tt.reserve(st[x].size());for(int id:st[x]){array<int,4> q;int k=0;for(int i=0;i<5;i++)if(pc[id].v[i]!=x)q[k++]=pc[id].v[i];tt.push_back(q);}
  stamp++;for(auto&q:tt)for(int y:q)if(mark[y]!=stamp){mark[y]=stamp;nb[y]=vs.size();vs.push_back(y);}
  int n=vs.size();vector<char> lo(n);int nl=0;for(int i=0;i<n;i++){int d=dt(x,vs[i]);lo[i]=d<0||(d==0&&vs[i]<x);nl+=lo[i];}if(nl==0||nl==n)return false;
  vector<int> uf(n);for(int i=0;i<n;i++)uf[i]=i;auto fd=[&](int a){while(uf[a]!=a)a=uf[a]=uf[uf[a]];return a;};
  vector<u64> E,F;int t3=0;for(auto&q:tt){int a[4],m=0;for(int i=0;i<4;i++){a[i]=nb[q[i]];}sort(a,a+4);
    for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(lo[a[i]]==lo[a[j]]){int p=fd(a[i]),r=fd(a[j]);if(p!=r)uf[p]=r;if(lo[a[i]])E.push_back((u64)a[i]*n+a[j]);}
    for(int o=0;o<4;o++){int c[3],k=0;for(int i=0;i<4;i++)if(i!=o)c[k++]=a[i];if(lo[c[0]]&&lo[c[1]]&&lo[c[2]])F.push_back(((u64)c[0]*n+c[1])*n+c[2]);}
    if(lo[a[0]]&&lo[a[1]]&&lo[a[2]]&&lo[a[3]])t3++;}
  int comp=0;for(int i=0;i<n;i++)comp+=fd(i)==i;if(comp!=2)return false;
  sort(E.begin(),E.end());E.erase(unique(E.begin(),E.end()),E.end());sort(F.begin(),F.end());F.erase(unique(F.begin(),F.end()),F.end());
  return nl-(int)E.size()+(int)F.size()-t3==1;}
long nl_=0,al=0,nf=0,af=0,cf=0,n3=0,a3=0,valid2=0,valid3=0;
double lam=0;double logvol(double v){return -eps*(v-V0)*(v-V0)-lam*(v-V0);}
void lengthmove(double sg){nl_++;int e=rg()%el.size();int a=eu[e],b=ev[e];double o=el[e],n=o*exp(sg*(2*U()-1));double dS=0,dV=0;
  static vector<int> w;w.clear();for(int id:st[a])if(hasv(pc[id],b)){double f0,V1,f1,V2;if(!shapeP(pc[id].v,f1,V2,a,b,n))return;shapeP(pc[id].v,f0,V1);dS-=f1-f0;dV+=V2-V1;for(int i=0;i<5;i++){int y=pc[id].v[i];if(y!=a&&y!=b)w.push_back(y);}}
  sort(w.begin(),w.end());w.erase(unique(w.begin(),w.end()),w.end());for(int y:w){double p=L(a,y),q=L(b,y);dS+=2*M_PI*(area(n,p,q)-area(o,p,q));}
  double lr=bta*dS+logvol(Vt+dV)-logvol(Vt)+(1-pm)*log(n/o);if(lr>=0||U()<exp(lr)){el[e]=n;S+=dS;Vt+=dV;al++;}}
// distance^2 of r,s across the shared tetrahedron t[4], flat
double across(int r,int s,const int*t){double g[3][3],br[3],bs[3];for(int i=0;i<3;i++){br[i]=(L(t[0],r)+L(t[0],t[i+1])-L(r,t[i+1]))/2;bs[i]=(L(t[0],s)+L(t[0],t[i+1])-L(s,t[i+1]))/2;for(int j=0;j<3;j++)g[i][j]=(L(t[0],t[i+1])+L(t[0],t[j+1])-(i==j?0:L(t[i+1],t[j+1])))/2;}
  double d=g[0][0]*(g[1][1]*g[2][2]-g[1][2]*g[1][2])-g[0][1]*(g[0][1]*g[2][2]-g[1][2]*g[0][2])+g[0][2]*(g[0][1]*g[1][2]-g[1][1]*g[0][2]);if(d<=0)return -1;double v[3][3];
  v[0][0]=(g[1][1]*g[2][2]-g[1][2]*g[1][2])/d;v[1][1]=(g[0][0]*g[2][2]-g[0][2]*g[0][2])/d;v[2][2]=(g[0][0]*g[1][1]-g[0][1]*g[0][1])/d;v[0][1]=v[1][0]=(g[0][2]*g[1][2]-g[0][1]*g[2][2])/d;v[0][2]=v[2][0]=(g[0][1]*g[1][2]-g[0][2]*g[1][1])/d;v[1][2]=v[2][1]=(g[0][1]*g[0][2]-g[0][0]*g[1][2])/d;
  double rr=0,ss=0,rs=0;for(int i=0;i<3;i++)for(int j=0;j<3;j++){rr+=br[i]*v[i][j]*br[j];ss+=bs[i]*v[i][j]*bs[j];rs+=br[i]*v[i][j]*bs[j];}
  double hr=L(t[0],r)-rr,hs=L(t[0],s)-ss;if(hr<0||hs<0)return -1;return L(t[0],r)+L(t[0],s)-2*(rs-sqrt(hr*hs));}
// ways to see the link of edge a,b as two tips over a ring. returns count, picks one
int tips(int a,int b,int&r,int&s,vector<array<int,2>>&ring,int wantr=-1,int wants=-1){static vector<int> ids;ids.clear();for(int id:st[a])if(hasv(pc[id],b))ids.push_back(id);int m2=ids.size();if(m2&1||m2<6)return 0;int m=m2/2;map<int,int> deg;for(int id:ids)for(int i=0;i<5;i++){int y=pc[id].v[i];if(y!=a&&y!=b)deg[y]++;}if((int)deg.size()!=m+2)return 0;
  vector<int> c;for(auto&d:deg)if(d.second==m)c.push_back(d.first);vector<pair<int,int>> good;for(size_t i=0;i<c.size();i++)for(size_t j=i+1;j<c.size();j++){bool ok=true;for(int id:ids)if(hasv(pc[id],c[i])==hasv(pc[id],c[j])){ok=false;break;}if(ok)good.push_back({c[i],c[j]});}
  if(good.empty())return 0;pair<int,int> g;if(wantr>=0){if(wantr>wants)swap(wantr,wants);g={wantr,wants};}else g=good[rg()%good.size()];r=g.first;s=g.second;ring.clear();for(int id:ids)if(hasv(pc[id],r)){array<int,2> q;int k=0;for(int i=0;i<5;i++){int y=pc[id].v[i];if(y!=a&&y!=b&&y!=r)q[k++]=y;}ring.push_back(q);}return good.size();}
const double SF=.15;
double predict(int r,int s,int a,int b,vector<array<int,2>>&ring){double t=0;for(auto&q:ring){int w[4]={a,b,q[0],q[1]};double x=across(r,s,w);if(x<=0)return -1;t+=x;}return t/ring.size();}
void swapedge(int e,int a,int b,int r,int s,double l2){em.erase(key(a,b));em[key(r,s)]=e;eu[e]=r;ev[e]=s;el[e]=l2;}
void replace2(int a,int b,int r,int s,vector<array<int,2>>&ring){vector<int> ids;for(int id:st[a])if(hasv(pc[id],b))ids.push_back(id);for(int id:ids)rem(id);int k=0;for(auto&q:ring)for(int h=0;h<2;h++){int v[5]={r,s,h?b:a,q[0],q[1]};put(ids[k++],v);}}
bool flip2(int e=-1,bool force=false,int wr=-1,int ws=-1,double fl=0){nf++;if(e<0)e=rg()%el.size();int a=eu[e],b=ev[e],r,s;vector<array<int,2>> ring;int w1=tips(a,b,r,s,ring,wr,ws);if(!w1)return false;if(eid(r,s)>=0)return false;valid2++;double o=el[e];double n=rl(r,s);if(n<0){badg++;return false;}if(strict_)for(auto&q:ring)for(int h=0;h<2;h++){int v[5]={r,s,h?b:a,q[0],q[1]};if(!okstrict(v))return false;}
  double dS=0,dV=0;for(auto&q:ring)for(int h=0;h<2;h++){int v[5]={a,b,h?s:r,q[0],q[1]};double f,V;shapeP(v,f,V);dS+=f;dV-=V;}
  // new pieces: lengths with r,s = n
  em[key(r,s)]=e;double keep=el[e];el[e]=n;bool ok=true;for(auto&q:ring){for(int h=0;h<2&&ok;h++){int v[5]={r,s,h?b:a,q[0],q[1]};double f,V;if(!shapeP(v,f,V)){ok=false;break;}dS-=f;dV+=V;}if(!ok)break;}
  el[e]=keep;em.erase(key(r,s));if(!ok){bads++;return false;}
  vector<int> k;for(auto&q:ring){k.push_back(q[0]);k.push_back(q[1]);}sort(k.begin(),k.end());k.erase(unique(k.begin(),k.end()),k.end());
  double A=0;for(int y:k)A+=area(n,L(r,y),L(s,y))-area(o,L(a,y),L(b,y));A+=area(n,L(r,a),L(s,a))+area(n,L(r,b),L(s,b))-area(o,L(a,r),L(b,r))-area(o,L(a,s),L(b,s));dS+=2*M_PI*A;
  if(!force){double lr=bta*dS+logvol(Vt+dV)-logvol(Vt);
    // number of ways back
    double pre=U();if(lr<0&&pre>exp(lr)*20)return false;
    replace2(a,b,r,s,ring);swapedge(e,a,b,r,s,n);vector<array<int,2>> r2;int x,y;int w2=tips(r,s,x,y,r2,a,b);lr+=log((double)w1/w2);bool acc=lr>=0||pre<exp(lr);
    if(acc&&causal){vector<int> c2=k;c2.push_back(a);c2.push_back(b);c2.push_back(r);c2.push_back(s);for(int z:c2)if(!okpast(z)){acc=false;cf++;break;}}
    if(!acc){replace2(r,s,a,b,ring);swapedge(e,r,s,a,b,o);return false;}}
  else{replace2(a,b,r,s,ring);swapedge(e,a,b,r,s,n);}
  S+=dS;Vt+=dV;af++;return true;}
bool flip3(){n3++;int id=rg()%pc.size();int i=rg()%5,j=rg()%4;if(j>=i)j++;int t[3],k=0;for(int q=0;q<5;q++)if(q!=i&&q!=j)t[k++]=pc[id].v[q];vector<int> ids;for(int x:st[t[0]])if(hasv(pc[x],t[1])&&hasv(pc[x],t[2]))ids.push_back(x);if(ids.size()!=3)return false;
  vector<int> o;for(int x:ids)for(int q=0;q<5;q++){int y=pc[x].v[q];if(y!=t[0]&&y!=t[1]&&y!=t[2])o.push_back(y);}sort(o.begin(),o.end());o.erase(unique(o.begin(),o.end()),o.end());if(o.size()!=3)return false;for(int x:st[o[0]])if(hasv(pc[x],o[1])&&hasv(pc[x],o[2]))return false;valid3++;
  double dS=0,dV=0;for(int x:ids){double f,V;shapeP(pc[x].v,f,V);dS+=f;dV-=V;}int nv[3][5];for(int h=0;h<3;h++){int q[5]={o[0],o[1],o[2],t[(h+1)%3],t[(h+2)%3]};copy(q,q+5,nv[h]);double f,V;if(strict_&&!okstrict(q))return false;if(!shapeP(q,f,V)){bads++;return false;}dS-=f;dV+=V;}
  dS+=2*M_PI*(area(L(o[0],o[1]),L(o[1],o[2]),L(o[0],o[2]))-area(L(t[0],t[1]),L(t[1],t[2]),L(t[0],t[2])));double lr=bta*dS+logvol(Vt+dV)-logvol(Vt);if(lr<0&&U()>exp(lr))return false;
  P old[3];for(int h=0;h<3;h++){old[h]=pc[ids[h]];rem(ids[h]);}for(int h=0;h<3;h++)put(ids[h],nv[h]);
  if(causal)for(int z:{o[0],o[1],o[2],t[0],t[1],t[2]})if(!okpast(z)){cf++;for(int h=0;h<3;h++)rem(ids[h]);for(int h=0;h<3;h++)put(ids[h],old[h].v);return false;}
  S+=dS;Vt+=dV;a3++;return true;}

void delpiece(int id){rem(id);int l=pc.size()-1;if(id!=l){for(int i=0;i<5;i++){auto&s=st[pc[l].v[i]];for(size_t k=0;k<s.size();k++)if(s[k]==l)s[k]=id;}pc[id]=pc[l];}pc.pop_back();}
void newpiece(const int*v){pc.push_back({});put(pc.size()-1,v);}
void addlink(int a,int b,double l){em[key(a,b)]=el.size();eu.push_back(a);ev.push_back(b);el.push_back(l);}
void dellink(int a,int b){auto it=em.find(key(a,b));int e=it->second,l=el.size()-1;em.erase(it);if(e!=l){eu[e]=eu[l];ev[e]=ev[l];el[e]=el[l];em[key(eu[e],ev[e])]=e;}eu.pop_back();ev.pop_back();el.pop_back();}
int newev(int t){int m;if(freeid.size()){m=freeid.back();freeid.pop_back();}else{m=tick.size();tick.push_back(0);st.push_back({});}tick[m]=t;nev++;return m;}
void killev(int m){st[m].clear();freeid.push_back(m);nev--;}
typedef array<int,3> A3;
// all ways in which event m sits on a link a-b
int seats(int m,vector<array<int,2>>&good){good.clear();auto&s=st[m];int n=s.size();if(n&1)return 0;map<int,int> d;for(int id:s)for(int i=0;i<5;i++)if(pc[id].v[i]!=m)d[pc[id].v[i]]++;vector<int> c;for(auto&x:d)if(x.second==n/2)c.push_back(x.first);
  for(size_t i=0;i<c.size();i++)for(size_t j=i+1;j<c.size();j++){int a=c[i],b=c[j];if(eid(a,b)>=0)continue;int g=dt(a,b);if(abs(g)<2||abs(g)>4)continue;if(g<0){swap(a,b);g=-g;}int h=dt(a,m);if(h<1||h>=g)continue;
    vector<A3> A,B;bool ok=true;for(int id:s){bool ha=hasv(pc[id],a),hb=hasv(pc[id],b);if(ha==hb){ok=false;break;}A3 q;int k=0;for(int z=0;z<5;z++){int y=pc[id].v[z];if(y!=m&&y!=a&&y!=b)q[k++]=y;}sort(q.begin(),q.end());(ha?A:B).push_back(q);}
    if(!ok||A.size()!=B.size())continue;sort(A.begin(),A.end());sort(B.begin(),B.end());if(A!=B)continue;good.push_back({a,b});}
  return good.size();}
long ta=0,aa=0,tr_=0,ar=0;
void ring3(int a,int b,vector<A3>&R,vector<int>&w,vector<array<int,2>>&ed,int skip){R.clear();w.clear();ed.clear();for(int id:st[a])if(hasv(pc[id],b)){A3 q;int k=0;for(int z=0;z<5;z++){int y=pc[id].v[z];if(y!=a&&y!=b)q[k++]=y;}sort(q.begin(),q.end());R.push_back(q);for(int y:q)w.push_back(y);ed.push_back({q[0],q[1]});ed.push_back({q[0],q[2]});ed.push_back({q[1],q[2]});}
  sort(w.begin(),w.end());w.erase(unique(w.begin(),w.end()),w.end());sort(ed.begin(),ed.end());ed.erase(unique(ed.begin(),ed.end()),ed.end());}
// price of an event at tick tm on link a-b against no event. false if some piece is not real
bool cost(int a,int b,const vector<A3>&R,const vector<int>&w,const vector<array<int,2>>&ed,int tm,double&dS,double&dV){auto g=[&](int x){int d=(tick[x]-tm)%T_;if(d<0)d+=T_;if(2*d>T_)d-=T_;d=abs(d);return d>4?-1.:RL[d];};
  double la=g(a),lb=g(b),lab=RL[abs(dt(a,b))];if(la<0||lb<0)return false;map<int,double> lw;for(int y:w){double x=g(y);if(x<0)return false;lw[y]=x;}dS=dV=0;
  for(auto&q:R){double l[5][5]={{0}};int v[5]={a,b,q[0],q[1],q[2]};auto fill=[&](int x,int skip){int u[4],k=0;for(int i=0;i<5;i++)if(i!=skip)u[k++]=v[i];for(int i=0;i<4;i++){double z=u[i]==a?la:u[i]==b?lb:lw[u[i]];l[0][i+1]=l[i+1][0]=z;for(int j=0;j<4;j++)l[i+1][j+1]=i==j?0:L(u[i],u[j]);}};double f,V;
    fill(0,1);if(!shape(l,f,V))return false;dS-=f;dV+=V;fill(0,0);if(!shape(l,f,V))return false;dS-=f;dV+=V;
    double o[5][5];for(int i=0;i<5;i++)for(int j=0;j<5;j++)o[i][j]=i==j?0:((i<2&&j<2)?lab:L(v[i],v[j]));if(!shape(o,f,V))return false;dS+=f;dV-=V;}
  double A=0;for(int y:w)A+=area(la,lw[y],L(a,y))+area(lb,lw[y],L(b,y))-area(lab,L(a,y),L(b,y));for(auto&q:ed)A+=area(lw[q[0]],lw[q[1]],L(q[0],q[1]));dS+=2*M_PI*A;return true;}
void doadd(int a,int b,const vector<A3>&R,const vector<int>&w,int m){vector<int> ids;for(int id:st[a])if(hasv(pc[id],b))ids.push_back(id);sort(ids.rbegin(),ids.rend());for(int id:ids)delpiece(id);dellink(a,b);addlink(m,a,rl(m,a));addlink(m,b,rl(m,b));for(int y:w)addlink(m,y,rl(m,y));for(auto&q:R){int v[5]={a,m,q[0],q[1],q[2]};newpiece(v);v[0]=b;newpiece(v);}}
void dorem(int a,int b,const vector<A3>&R,const vector<int>&w,int m){vector<int> ids=st[m];sort(ids.rbegin(),ids.rend());for(int id:ids)delpiece(id);dellink(m,a);dellink(m,b);for(int y:w)dellink(m,y);addlink(a,b,rl(a,b));for(auto&q:R){int v[5]={a,b,q[0],q[1],q[2]};newpiece(v);}}
vector<A3> R_;vector<int> w_;vector<array<int,2>> e_,g_;
bool add(int fe=-1,int ft=-1,bool force=false,int*out=0){ta++;int N1=el.size(),e=fe<0?rg()%N1:fe,a=eu[e],b=ev[e];int g=dt(a,b);if(g<0){swap(a,b);g=-g;}if(g<2)return false;int h=ft<0?1+rg()%(g-1):ft,tm=((tick[a]+h)%T_+T_)%T_;ring3(a,b,R_,w_,e_,-1);double dS,dV;if(!cost(a,b,R_,w_,e_,tm,dS,dV))return false;
  double lr=bta*dS+logvol(Vt+dV)-logvol(Vt)+log((double)N1*(g-1)/(nev+1)),u=U();if(!force&&lr<0&&u>exp(lr))return false; // seats back can only lower this
  auto R=R_;auto w=w_;int m=newev(tm);doadd(a,b,R,w,m);int np=seats(m,g_);bool ok=np>0&&(force||(lr-log((double)np)>=0||u<exp(lr-log((double)np))));
  if(ok&&causal){ok=okpast(m)&&okpast(a)&&okpast(b);for(size_t i=0;ok&&i<w.size();i++)ok=okpast(w[i]);if(!ok)cf++;}
  if(!ok){dorem(a,b,R,w,m);killev(m);return false;}S+=dS;Vt+=dV;aa++;if(out)*out=m;return true;}
bool remove_(int m=-1,bool force=false){tr_++;if(m<0)do m=rg()%tick.size();while(st[m].empty());int np=seats(m,g_);if(!np)return false;auto s=g_[rg()%np];int a=s[0],b=s[1];
  // ring read from the half that holds a
  R_.clear();w_.clear();e_.clear();for(int id:st[m])if(hasv(pc[id],a)){A3 q;int k=0;for(int z=0;z<5;z++){int y=pc[id].v[z];if(y!=a&&y!=m)q[k++]=y;}sort(q.begin(),q.end());R_.push_back(q);for(int y:q)w_.push_back(y);e_.push_back({q[0],q[1]});e_.push_back({q[0],q[2]});e_.push_back({q[1],q[2]});}
  sort(w_.begin(),w_.end());w_.erase(unique(w_.begin(),w_.end()),w_.end());sort(e_.begin(),e_.end());e_.erase(unique(e_.begin(),e_.end()),e_.end());double dS,dV;if(!cost(a,b,R_,w_,e_,tick[m],dS,dV))return false;int g=abs(dt(a,b));long N1=el.size()-w_.size()-1;
  double lr=-bta*dS+logvol(Vt-dV)-logvol(Vt)-log((double)N1*(g-1)/nev)+log((double)np);if(!force&&lr<0&&U()>exp(lr))return false;
  auto R=R_;auto w=w_;int tm=tick[m];dorem(a,b,R,w,m);bool ok=true;if(causal){ok=okpast(a)&&okpast(b);for(size_t i=0;ok&&i<w.size();i++)ok=okpast(w[i]);if(!ok)cf++;}
  if(!ok){doadd(a,b,R,w,m);return false;}killev(m);S-=dS;Vt-=dV;ar++;return true;}
void build(int T){ // sphere: all chains of proper nonempty subsets of {0..4}; colour = size-1
  T_=T;map<pair<int,int>,int> id;auto get=[&](int s,int k){int c=__builtin_popcount(s)-1,t=c+4*k;t%=T;auto q=make_pair(s,t);auto it=id.find(q);if(it!=id.end())return it->second;int m=newev(t);id[q]=m;return m;};
  int p[5]={0,1,2,3,4};do{int s[4],x=0;for(int i=0;i<4;i++){x|=1<<p[i];s[i]=x;}for(int k=0;k<T/4;k++)for(int c=0;c<4;c++){int v[5];for(int i=0;i<5;i++){int z=c+i;v[i]=get(s[z%4],k+z/4);}newpiece(v);for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)if(eid(v[i],v[j])<0)addlink(v[i],v[j],RL[j-i]);}}while(next_permutation(p,p+5));}
bool wallsok(){map<array<int,4>,int> f;for(auto&p:pc)for(int o=0;o<5;o++){array<int,4> q;int k=0;for(int j=0;j<5;j++)if(j!=o)q[k++]=p.v[j];sort(q.begin(),q.end());f[q]++;}for(auto&x:f)if(x.second!=2)return false;return true;}
int main(int c,char**v){int T=atoi(v[1]);double tgt=atof(v[2]),N=atof(v[3]);double secs=atof(v[4]);rg.seed(atoi(v[5]));int fat=atoi(v[6]);FILE*o=fopen(v[7],"w");build(T);bta=log(2)/(2*M_PI)/2.4017*N;pm=0;if(!total(S,Vt)){puts("bad start");return 1;}
  int bad=0;for(size_t x=0;x<st.size();x++)bad+=!okpast(x);double v1=24*0.0427667;V0=tgt*v1;printf("start: events %ld links %zu pieces %zu weight %.3f volume/event %.4f walls %d bad pasts %d\n",nev,el.size(),pc.size(),bta*S,Vt/nev,wallsok(),bad);
  {double s0=S,q0=Vt,w=0;int d=0;eps=0;for(int q=0;q<4000&&d<200;q++){int m;double s1=S;if(!add(-1,-1,true,&m))continue;double s2,q2;if(d%20==0){total(s2,q2);w=max(w,fabs(s2-S)+fabs(q2-Vt));}if(remove_(m,true)&&fabs(S-s1)<1e-9)d++;}printf("add/remove test: %d done and undone, left over %.1e %.1e, tracked against recomputed %.1e, walls %d\n",d,fabs(S-s0),fabs(Vt-q0),w,wallsok());ta=aa=tr_=ar=0;}
  eps=1/(2*pow(.03*V0,2));lam=(c>8?atof(v[8]):4)/v1;clock_t t0=clock();long sw=0,ns=0;double Vm=0;
  while((clock()-t0)/(double)CLOCKS_PER_SEC<secs){double el_t=(clock()-t0)/(double)CLOCKS_PER_SEC;long M=pc.size();for(long i=0;i<M;i++){double u=U();if(u<.25)flip2();else if(u<.5)flip3();else if(u<.75)add();else remove_();}sw++;
    if(el_t<secs*.35){V0=(fat&&el_t<secs*.12?3:1)*tgt*v1;lam+=max(-.03,min(.03,.1*(Vt-V0)/V0))/v1;}
    if(sw%5==0){fprintf(o,"%ld %.2f %.3f %.1f %d",sw,el_t,S*bta/nev,Vt/v1,(int)pc.size());vector<double> a(T,0),b(T,0);for(size_t m=0;m<tick.size();m++)if(st[m].size()){a[tick[m]]++;}for(auto&p:pc)for(int i=0;i<5;i++)b[tick[p.v[i]]]+=.2;for(int i=0;i<T;i++)fprintf(o," %g",a[i]);for(int i=0;i<T;i++)fprintf(o," %.1f",b[i]);fprintf(o,"\n");}
  }
  double s2,q2;bool real=total(s2,q2);size_t mx=0;for(auto&s:st)mx=max(mx,s.size());printf("end: sweeps %ld events %ld pieces %zu (%.1f per event) volume %.1f of %.1f price-per-volume %.4f | ln W per event %.3f | busiest event %zu pieces, share %.4f | real %d tracked-recomputed %.1e %.1e walls %d | accepted: flips %ld/%ld %ld/%ld add %ld/%ld remove %ld/%ld\n",sw,nev,pc.size(),pc.size()/(double)nev,Vt/v1,tgt,lam*v1,bta*S/nev,mx,mx/(double)pc.size(),real,fabs(s2-S),fabs(q2-Vt),wallsok(),af,valid2,a3,valid3,aa,ta,ar,tr_);fclose(o);{FILE*g=fopen((string(v[7])+".web").c_str(),"w");for(auto&p:pc){for(int i=0;i<5;i++)fprintf(g,"%d %d ",p.v[i],tick[p.v[i]]);fprintf(g,"\n");}fclose(g);}}
