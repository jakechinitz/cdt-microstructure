#include <bits/stdc++.h>
using namespace std;typedef double R;typedef array<int,4> P;
const R q3=1/sqrt(3.);const R N3[4][3]={{q3,q3,q3},{q3,-q3,-q3},{-q3,q3,-q3},{-q3,-q3,q3}};
struct B{int l[4],t;};
struct Hist{int n,TM;vector<B> bs;vector<array<int8_t,4>> ht;unordered_map<long,int> ids;vector<long> key;vector<array<int,5>> pc;vector<array<int,4>> arr;vector<int> tick;
 long xi(const P&x)const{return ((long)x[3]*n+x[0])*n*n+x[1]*n+x[2];}P unx(long k)const{P x;x[2]=k%n;k/=n;x[1]=k%n;k/=n;x[0]=k%n;x[3]=k/n;return x;}
 P mv(P x,int i)const{if(i<3)x[i]=(x[i]+1)%n;x[3]++;return x;}
 array<int8_t,4> hh(const P&x)const{array<int8_t,4> h{0,0,0,0};int l[4]={x[0],x[1],x[2],(((x[3]-x[0]-x[1]-x[2])%n)+n)%n};for(auto&b:bs){int d[4],s=0;for(int i=0;i<4;i++){d[i]=((l[i]-b.l[i])%n+n)%n;s+=d[i];}if(s<=x[3]-b.t)for(int i=0;i<4;i++)h[i]+=d[i]==0;}return h;}
 int vid(const P&x,const P&r){long k=xi(x)*256+r[0]+4*r[1]+16*r[2]+64*r[3];auto it=ids.find(k);if(it!=ids.end())return it->second;int v=key.size();ids[k]=v;key.push_back(k);return v;}
 void build(int n_,int T,vector<array<int,4>> sp){n=n_;TM=T;for(auto&u:sp){B b;b.l[0]=u[0];b.l[1]=u[1];b.l[2]=u[2];b.l[3]=(((u[3]-u[0]-u[1]-u[2])%n)+n)%n;b.t=u[3];bs.push_back(b);}
  ids.reserve(n*n*n*(T+6)*3);
  for(int t=0;t<T;t++)for(int a=0;a<n;a++)for(int b=0;b<n;b++)for(int c=0;c<n;c++){P x={a,b,c,t};P e=x;for(int i=0;i<4;i++)e=mv(e,i);int m[4];for(int j=0;j<4;j++){P z=e;if(j<3)z[j]=(z[j]-1+n)%n;z[3]=t+3;m[j]=hh(z)[j];}
   int S[4]={m[0]+2,m[1]+2,m[2]+2,m[3]+2};vector<int> nd(S[0]*S[1]*S[2]*S[3]);auto ix=[&](const P&q){return ((q[0]*S[1]+q[1])*S[2]+q[2])*S[3]+q[3];};P q;
   for(q[0]=0;q[0]<S[0];q[0]++)for(q[1]=0;q[1]<S[1];q[1]++)for(q[2]=0;q[2]<S[2];q[2]++)for(q[3]=0;q[3]<S[3];q[3]++){P z=x;for(int i=0;i<4;i++)if(q[i]>m[i])z=mv(z,i);auto h=hh(z);P r;for(int i=0;i<4;i++)r[i]=q[i]<=m[i]?min(q[i],(int)h[i]):0;nd[ix(q)]=vid(z,r);}
   P r;for(r[0]=0;r[0]<=m[0];r[0]++)for(r[1]=0;r[1]<=m[1];r[1]++)for(r[2]=0;r[2]<=m[2];r[2]++)for(r[3]=0;r[3]<=m[3];r[3]++){int o[4]={0,1,2,3};do{P w=r;array<int,5> v;v[0]=nd[ix(w)];bool ok=true;for(int i=0;i<4&&ok;i++){w[o[i]]++;v[i+1]=nd[ix(w)];ok=v[i+1]!=v[i];}if(ok)pc.push_back(v);}while(next_permutation(o,o+4));}}
  int V=key.size();arr.assign(V,{-1,-1,-1,-1});for(int v=0;v<V;v++){P x=unx(key[v]>>8);int rr=key[v]&255;P r={rr&3,rr>>2&3,rr>>4&3,rr>>6&3};auto h=hh(x);for(int i=0;i<4;i++){P y=x,s=r;if(r[i]<h[i])s[i]++;else{y=mv(x,i);s[i]=0;}auto it=ids.find(xi(y)*256+s[0]+4*s[1]+16*s[2]+64*s[3]);if(it!=ids.end())arr[v][i]=it->second;}}
  tick.resize(V);vector<int> od(V);for(int v=0;v<V;v++){int rr=key[v]&255;int s=(rr&3)+(rr>>2&3)+(rr>>4&3)+(rr>>6&3);int t=unx(key[v]>>8)[3];tick[v]=t+s;od[v]=t*16+s;}vector<int> I(V);iota(I.begin(),I.end(),0);stable_sort(I.begin(),I.end(),[&](int a,int b){return od[a]<od[b];});for(int v:I)for(int i=0;i<4;i++)if(arr[v][i]>=0)tick[arr[v][i]]=max(tick[arr[v][i]],tick[v]+1);}
 R cost(int&bad){int V=key.size();unordered_map<long,R> sp;vector<vector<int>> want(V);for(auto&p:pc)for(int i=0;i<5;i++)for(int k=i+1;k<5;k++)want[p[i]].push_back(p[k]);
  sp.reserve(V*20);for(int a=0;a<V;a++){auto&w=want[a];if(w.empty())continue;sort(w.begin(),w.end());w.erase(unique(w.begin(),w.end()),w.end());int left=w.size();map<int,set<P>> fr;fr[a].insert(P{0,0,0,0});set<int> seen{a};
   for(int d=0;d<8&&left&&fr.size();d++){map<int,set<P>> nw;for(auto&x:fr)for(int i=0;i<4;i++){int y=arr[x.first][i];if(y<0||seen.count(y))continue;auto&S=nw[y];for(P s:x.second){s[i]++;int m=min({s[0],s[1],s[2],s[3]});for(int&z:s)z-=m;S.insert(s);}}
    for(auto&y:nw){seen.insert(y.first);if(binary_search(w.begin(),w.end(),y.first)){left--;R v[3]={0,0,0};for(auto&s:y.second)for(int f=0;f<4;f++)for(int g=0;g<3;g++)v[g]+=s[f]*N3[f][g];R c=y.second.size();sp[(long)a*V+y.first]=(v[0]*v[0]+v[1]*v[1]+v[2]*v[2])/c/c;}}fr.swap(nw);}
   bad+=0*left;}
  struct Hg{R a,s;};unordered_map<unsigned long long,Hg> H;H.reserve(pc.size()*3);
  for(auto&p:pc){R l[5][5];bool miss=false;for(int i=0;i<5;i++)for(int k=i+1;k<5;k++){auto it=sp.find((long)p[i]*V+p[k]);R z=0;if(it==sp.end())miss=true;else z=it->second;R T=tick[p[k]]-tick[p[i]];l[i][k]=l[k][i]=z+T*T/9;}
   if(miss){if(max({tick[p[0]],tick[p[4]]})<=TM-5)bad++;}
   R G[4][8];for(int i=0;i<4;i++)for(int k=0;k<4;k++){G[i][k]=(l[0][i+1]+l[0][k+1]-(i==k?0:l[i+1][k+1]))/2;G[i][k+4]=i==k;}bool good=true;for(int c=0;c<4;c++){if(G[c][c]<1e-9){good=false;break;}R f=1/G[c][c];for(int j=0;j<8;j++)G[c][j]*=f;for(int i=0;i<4;i++)if(i!=c){R e=G[i][c];for(int j=0;j<8;j++)G[i][j]-=e*G[c][j];}}
   if(!good){int mx=0;for(int v:p)mx=max(mx,tick[v]);if(mx<=TM-5)bad++;continue;}
   R U[5][5];U[0][0]=0;for(int i=0;i<4;i++){R s=0;for(int k=0;k<4;k++){U[i+1][k+1]=G[i][k+4];s-=G[i][k+4];}U[0][i+1]=U[i+1][0]=s;U[0][0]-=s;}
   for(int i=0;i<5;i++)for(int k=i+1;k<5;k++){int r[3],z=0;for(int x=0;x<5;x++)if(x!=i&&x!=k)r[z++]=x;unsigned long long key2=((unsigned long long)p[r[0]]*V+p[r[1]])*V+p[r[2]];auto&h=H[key2];h.s+=acos(max(-1.,min(1.,-U[i][k]/sqrt(U[i][i]*U[k][k]))));R a=l[r[0]][r[1]],b=l[r[1]][r[2]],d=l[r[0]][r[2]];h.a=sqrt(max(0.,2*(a*b+b*d+d*a)-a*a-b*b-d*d))/4;}}
  R S=0;for(auto&h:H){int c=h.first%V,a=h.first/V/V;if(tick[a]>=4&&tick[c]<=TM-5)S+=h.second.a*(2*M_PI-h.second.s);}return S;}};
R run(int n,int D,vector<array<int,4>> s,int&bad){Hist h;h.build(n,30+4*n+D,s);return h.cost(bad);}
int main(int c,char**a){int n=atoi(a[1]),DM=c>2?atoi(a[2]):2*n+1;int bad=0;double t0=time(0);R o0=run(n,0,{{0,0,0,8}},bad),o1=run(n+1,0,{{0,0,0,8}},bad);printf("width %d: one birth %.3f, one birth one wider %.3f\n",n,o0,o1);fflush(stdout);
 struct J{int D,p,k;};vector<J> Q;for(int D=0;D<=DM;D++){map<array<int,4>,pair<int,int>> C;for(int p=0;p<n*n*n;p++){int x=p%n,y=p/n%n,z=p/n/n;array<int,4> k={x,y,z,((D-x-y-z)%n+n)%n};sort(k.begin(),k.end());auto&q=C[k];if(!q.first)q.second=p;q.first++;}for(auto&e:C)Q.push_back({D,e.second.second,e.second.first});}
 vector<R> g(DM+1,0),lo(DM+1,1e9),hi(DM+1,-1e9);
 #pragma omp parallel for schedule(dynamic,1) reduction(+:bad)
 for(int i=(int)Q.size()-1;i>=0;i--){auto&j=Q[i];int b=0;R e=run(n,j.D,{{0,0,0,8},{j.p%n,j.p/n%n,j.p/n/n,8+j.D}},b)-o0-o1;bad+=b;
  #pragma omp critical
  {g[j.D]+=e*j.k/(n*n*n);lo[j.D]=min(lo[j.D],e);hi[j.D]=max(hi[j.D],e);}}
 R tot=0;for(int D=0;D<=DM;D++)tot+=(D?2:1)*g[D]/3;printf("width %d gaps 0-%d runs %zu bad %d | cross %.3f | Einstein bare 6 n dL^3 = %.1f ratio %.3f | by gap:",n,DM,Q.size(),bad,tot,6*n*pow(1.4548,3),tot/(6*n*pow(1.4548,3)));for(int D=0;D<=DM;D++)printf(" %.2f",g[D]);printf(" | %.0fs\n",time(0)-t0);}
