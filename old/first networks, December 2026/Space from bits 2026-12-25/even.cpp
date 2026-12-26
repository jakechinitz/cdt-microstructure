#include <bits/stdc++.h>
using namespace std;typedef array<int,4> A4;
int main(int c,char**v){int L=atoi(v[1]),T=atoi(v[2]);char mode=v[3][0];double b0=atof(v[4]),cc=atof(v[5]);mt19937_64 g(atoi(v[6]));int tb=atoi(v[7]);int TT=T+8;uniform_real_distribution<double> U(0,1);auto t0=chrono::steady_clock::now();
 vector<A4> out;vector<int> lb,rem,par,org;auto id=[&](int t,int a,int d,int e){return ((t*L+a%L)*L+d%L)*L+e%L;};
 for(int t=0;t<=TT;t++)for(int a=0;a<L;a++)for(int d=0;d<L;d++)for(int e=0;e<L;e++){if(t==TT)out.push_back({-1,-1,-1,-1});else out.push_back({id(t+1,a+1,d,e),id(t+1,a,d+1,e),id(t+1,a,d,e+1),id(t+1,a,d,e)});lb.push_back(t);rem.push_back(t?4:0);par.push_back(t?4:0);org.push_back((((4*a-t+4*TT*L)%(4*L))/4*L+((4*d-t+4*TT*L)%(4*L))/4)*L+((4*e-t+4*TT*L)%(4*L))/4);}
 vector<int> lay(L*L*L),nx,st,yy;iota(lay.begin(),lay.end(),0);int stamp=0;long nb=0;vector<double> K(T+1,0),E(T+1,0);vector<long> B(T+1,0);double open=0;double V0=L*L*L;
 for(int t=0;t<=T;t++){
  // rate now
  double H=0;if(t>=7)H=log(K[t-1]/K[t-7])/18;double b=0,LL=0;
  auto dens=[&](double V){double a3=V/V0;return a3/(a3+cc*1.0);}; // D: density builds up, half way at V = cc V0
  if(mode=='A')b=b0;if(mode=='B'||mode=='F')b=t<=tb?b0:0;
  if(mode=='C')b=t<=tb?b0:atof(v[8])*max(0.,H);
  if(mode=='D'){if(t<=tb)b=b0;else{double L1=dens(K[t-1]),L0=t>=7?dens(K[t-7]):L1;b=atof(v[8])*max(0.,(L1-L0)/6/6+H*L1);}}
  E[t]=lay.size();vector<int> q;for(int u:lay)if(U(g)<(mode=='F'&&t>tb?atof(v[8])*(4-par[u])*.25:b))q.push_back(u);
  for(int u0:q){nb++;B[t]++;int j0=g()%4;for(int jj=0;jj<4;jj++){int j=(j0+jj)%4;if(out[u0][j]<0)continue;st.resize(out.size(),0);yy.resize(out.size(),0);stamp++;vector<int> S{u0};st[u0]=stamp;
    for(size_t i=0;i<S.size();i++){int u=S[i];for(int k=0;k<4;k++)if(k!=j){int w=out[u][k];if(w>=0){lb[w]=max(lb[w],lb[u]+1);if(st[w]!=stamp&&out[w][j]>=0&&lb[w]<TT){st[w]=stamp;S.push_back(w);}}}}
    int base=out.size();for(size_t i=0;i<S.size();i++)yy[S[i]]=base+i;out.resize(base+S.size());lb.resize(base+S.size());rem.resize(base+S.size(),0);par.resize(base+S.size(),0);org.resize(base+S.size());
    for(int u:S){A4 o;int y=yy[u];for(int k=0;k<4;k++){int w=out[u][k];o[k]=k==j?w:(w<0||st[w]!=stamp?-1:yy[w]);}out[y]=o;lb[y]=lb[u]+1;org[y]=org[u];rem[y]++;par[y]++;for(int k=0;k<4;k++)if(k!=j&&o[k]>=0)rem[o[k]]++,par[o[k]]++;}
    for(int u:S){int y=yy[u];lb[out[u][j]]=max(lb[out[u][j]],lb[y]+1);out[u][j]=y;}}
   if(out.size()>45000000){printf("FULL\n");return 1;}}
  nx.clear();for(int u:lay){for(int w:out[u]){open++;if(w>=0&&--rem[w]==0)nx.push_back(w);}}
  K[t]=open/4;for(int w:nx)open-=par[w];swap(lay,nx);
  if(t%8==0&&t>=8){printf("tick %d V/V0 %.1f uneven by block width:",t,K[t]/K[0]);for(int w=1;w<=L/2;w++)if(L%w==0){int m=L/w;vector<double> n(m*m*m,0);for(int u:lay){int o=org[u];n[(o/(L*L)/w*m+o/L%L/w)*m+o%L/w]++;}double s=0,s2=0;for(double x:n)s+=x,s2+=x*x;s/=n.size();printf(" %d:%.3f",w,sqrt(max(0.,s2/n.size()/s/s-1)));}puts("");}
 }
 printf("births %ld events %zu %.1fs\n",nb,out.size(),chrono::duration<double>(chrono::steady_clock::now()-t0).count());}
