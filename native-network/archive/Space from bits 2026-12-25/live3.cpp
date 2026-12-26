#include <bits/stdc++.h>
using namespace std;typedef array<int,4> A4;
int main(int c,char**v){int L=atoi(v[1]),T=atoi(v[2]);char mode=v[3][0];double b0=atof(v[4]),cc=atof(v[5]);mt19937_64 g(atoi(v[6]));int tb=atoi(v[7]);int TT=T+8;uniform_real_distribution<double> U(0,1);auto t0=chrono::steady_clock::now();
 vector<A4> out;vector<int> lb,rem,par;vector<char> cp;auto id=[&](int t,int a,int d,int e){return ((t*L+a%L)*L+d%L)*L+e%L;};
 for(int t=0;t<=TT;t++)for(int a=0;a<L;a++)for(int d=0;d<L;d++)for(int e=0;e<L;e++){if(t==TT)out.push_back({-1,-1,-1,-1});else out.push_back({id(t+1,a+1,d,e),id(t+1,a,d+1,e),id(t+1,a,d,e+1),id(t+1,a,d,e)});lb.push_back(t);rem.push_back(t?4:0);par.push_back(t?4:0);cp.push_back(0);}
 vector<int> lay(L*L*L),nx,st,yy;iota(lay.begin(),lay.end(),0);int stamp=0;long nb=0;vector<double> K(T+1,0),E(T+1,0);vector<long> B(T+1,0);double open=0;double V0=L*L*L;
 for(int t=0;t<=T;t++){
  // rate now
  double H=0;if(t>=7)H=log(K[t-1]/K[t-7])/18;double b=0,LL=0;
  auto dens=[&](double V){double a3=V/V0;return a3/(a3+cc*1.0);}; // D: density builds up, half way at V = cc V0
  if(mode=='A')b=b0;if(mode=='B'||mode=='F')b=t<=tb?b0:0;
  if(mode=='C')b=t<=tb?b0:atof(v[8])*max(0.,H);
  if(mode=='D'){if(t<=tb)b=b0;else{double L1=dens(K[t-1]),L0=t>=7?dens(K[t-7]):L1;b=atof(v[8])*max(0.,(L1-L0)/6/6+H*L1);}}
  E[t]=lay.size();vector<int> q;for(int u:lay)if(U(g)<(mode=='F'&&t>tb?atof(v[8])*(4-par[u])*.25:b))q.push_back(u);
  for(int u0:q){nb++;B[t]++;int j0=g()%4;for(int jj=0;jj<4;jj++){int j=(j0+jj)%4;auto top=[&](int e){while(out[e][j]>=0&&(cp[out[e][j]]>>j&1))e=out[e][j];return e;};int t0=top(u0);if(out[t0][j]<0)continue;st.resize(out.size(),0);yy.resize(out.size(),0);stamp++;vector<int> S{t0};st[t0]=stamp;
    for(size_t i=0;i<S.size();i++){int u=S[i];for(int k=0;k<4;k++)if(k!=j){int w=out[u][k];if(w<0)continue;lb[w]=max(lb[w],lb[u]+1);w=top(w);if(st[w]!=stamp&&out[w][j]>=0&&lb[w]<TT){st[w]=stamp;S.push_back(w);}}}
    int base=out.size();for(size_t i=0;i<S.size();i++)yy[S[i]]=base+i;size_t nn=base+S.size();out.resize(nn);lb.resize(nn);cp.resize(nn,0);rem.resize(nn,0);par.resize(nn,0);
    for(int u:S){A4 o;int y=yy[u];for(int k=0;k<4;k++){int w=out[u][k];if(k==j)o[k]=w;else if(w<0)o[k]=-1;else{int q=out[w][j];if(q>=0&&(cp[q]>>j&1))o[k]=q;else o[k]=st[w]==stamp?yy[w]:-1;}}out[y]=o;cp[y]=cp[u]|(1<<j);lb[y]=lb[u]+1;rem[y]++;par[y]++;for(int k=0;k<4;k++)if(k!=j&&o[k]>=0)rem[o[k]]++,par[o[k]]++;}
    for(int u:S){int y=yy[u];lb[out[u][j]]=max(lb[out[u][j]],lb[y]+1);out[u][j]=y;}}
   if(out.size()>45000000){printf("FULL\n");return 1;}}
  nx.clear();for(int u:lay){for(int w:out[u]){open++;if(w>=0&&--rem[w]==0)nx.push_back(w);}}
  K[t]=open/4;for(int w:nx)open-=par[w];swap(lay,nx);
 }
 printf("RUN %c b0 %g c %g seed %s births %ld events %zu %.1fs\n",mode,b0,cc,v[6],nb,out.size(),chrono::duration<double>(chrono::steady_clock::now()-t0).count());for(int t=0;t<=T;t++)printf("%d %.2f %.0f %ld\n",t,K[t],E[t],B[t]);puts("END");}
