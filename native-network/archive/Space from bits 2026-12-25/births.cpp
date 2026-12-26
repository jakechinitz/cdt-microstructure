// history as four next-maps; copies of sheets begin at random events and spread to their future
#include <bits/stdc++.h>
using namespace std; typedef array<int,4> A4;
int main(int c,char**v){int L=atoi(v[1]),T=atoi(v[2]);double b=atof(v[3]);mt19937_64 g(atoi(v[4]));long cap=atol(v[5]);
 // native: Z^4 modulo space translations. use coords (x1,x2,x3) mod L at each tick t (x4=t-x1-x2-x3); period L in d1-d4,d2-d4,d3-d4
 vector<A4> out;auto id=[&](int t,int a,int d,int e){return ((t*L+(a%L))*L+(d%L))*L+(e%L);};
 for(int t=0;t<=T;t++)for(int a=0;a<L;a++)for(int d=0;d<L;d++)for(int e=0;e<L;e++){if(t==T)out.push_back({-1,-1,-1,-1});else out.push_back({id(t+1,a+1,d,e),id(t+1,a,d+1,e),id(t+1,a,d,e+1),id(t+1,a,d,e)});}
 uniform_real_distribution<double> U(0,1);
 // births: process events in order of a queue; time order kept with longest-chain level computed at the end; events processed in random order
 vector<int> q;size_t n0=out.size();for(size_t i=0;i<n0;i++)if(U(g)<b)q.push_back(i);shuffle(q.begin(),q.end(),g);
 vector<int> mark;long births=0;bool full=false;
 for(size_t z=0;z<q.size()&&!full;z++){int u0=q[z],j=g()%4;births++;vector<int> S{u0};unordered_map<int,int> y;y[u0]=-1;
  for(size_t i=0;i<S.size();i++)for(int k=0;k<4;k++)if(k!=j){int w=out[S[i]][k];if(w>=0&&!y.count(w)){y[w]=-1;S.push_back(w);}}
  int base=out.size();for(size_t i=0;i<S.size();i++)y[S[i]]=base+i;
  for(int u:S){A4 o;for(int k=0;k<4;k++)o[k]=(k==j)?out[u][j]:(out[u][k]<0?-1:y[out[u][k]]);out.push_back(o);if(U(g)<b)q.push_back(out.size()-1);}
  for(int u:S)if(out[u][j]>=0)out[u][j]=y[u];
  if((long)out.size()>cap)full=true;}
 int N=out.size();vector<int> in(N,0),lev(N,0),deg;vector<array<char,4>> fam(N,{0,0,0,0});int badin=0;
 for(int i=0;i<N;i++)for(int k=0;k<4;k++)if(out[i][k]>=0){in[out[i][k]]++;if(fam[out[i][k]][k]++)badin++;}
 deg=in;vector<int> st;for(int i=0;i<N;i++)if(!deg[i])st.push_back(i);size_t h=0;while(h<st.size()){int u=st[h++];for(int w:out[u])if(w>=0){lev[w]=max(lev[w],lev[u]+1);if(!--deg[w])st.push_back(w);}}
 // events with a cut-off future sit at level >= T
 int badout=0;for(int i=0;i<N;i++)if(lev[i]<T)for(int w:out[i])if(w<0){badout++;break;}
 printf("start %d cells a layer, b %.2g, births %ld, events %d%s, loops left out %d\n",L*L*L,b,births,N,full?" (CAP HIT)":"",(int)(N-st.size()));
 vector<long> links(T+1,0),miss(T+1,0),ev(T+1,0);for(int i=0;i<N;i++){if(lev[i]<=T){if(lev[i]>0)miss[lev[i]]+=4-in[i];ev[lev[i]]++;}for(int w:out[i])if(w>=0)for(int t=lev[i];t<min(lev[w],T);t++)links[t]++;}
 long badl=0;for(int t=1;t<T;t++)if(links[t]-links[t-1]!=miss[t])badl++;
 printf(" (a) events before the end without 4 out: %d; doubled inputs of a family: %d\n (b) ticks where new links differ from missing inputs: %ld\n links/4 by tick:",badout,badin,badl);for(int t=0;t<T;t+=max(1,T/12))printf(" %ld",links[t]/4);printf(" | last %ld\n",links[T-1]/4);
 auto rate=[&](int a,int d){return log((double)links[d]/links[a])/(d-a);};printf(" (c) growth of cells per tick: 1st half %.4f, 2nd half %.4f, last quarter %.4f\n",rate(0,T/2),rate(T/2,T-1),rate(3*T/4,T-1));
 long m=0,e=0;for(int t=T/2;t<T;t++){m+=miss[t];e+=ev[t];}printf(" share of inputs missing, 2nd half %.4f\n",m/(4.*e));
 // final space: links crossing between ticks T-1 and T
 int t0=T-1;unordered_map<int,vector<int>> G;for(int i=0;i<N;i++)if(lev[i]<=t0)for(int w:out[i])if(w>=0&&lev[w]>t0){G[i].push_back(w);G[w].push_back(i);}
 vector<int> ks;map<int,int> dh;for(auto&p:G){ks.push_back(p.first);dh[p.second.size()]++;}printf(" final space %zu cells, links per cell:",ks.size());for(auto&p:dh)printf(" %d:%.3f",p.first,(double)p.second/ks.size());puts("");
 sort(ks.begin(),ks.end());vector<double> B(11,0);int ns=min<int>(400,ks.size());for(int s=0;s<ns;s++){int o=ks[g()%ks.size()];unordered_map<int,int> D;D[o]=0;vector<int> Q{o};for(size_t i=0;i<Q.size();i++){int d=D[Q[i]];if(d==10)break;for(int w:G[Q[i]])if(!D.count(w)){D[w]=d+1;Q.push_back(w);}}for(auto&p:D)for(int r=p.second;r<=10;r++)B[r]+=1./ns;}
 printf(" (d) cells within 1..10 steps:");for(int r=1;r<=10;r++)printf(" %.1f",B[r]);printf(" | exponent 4 to 8: %.2f\n",log(B[8]/B[4])/log(2.));fflush(stdout);}
