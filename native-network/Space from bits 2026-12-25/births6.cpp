// history as four next-maps; copies of sheets begin at random events and spread to their future
#include <bits/stdc++.h>
using namespace std; typedef array<int,4> A4;
int main(int c,char**v){int L=atoi(v[1]),T=atoi(v[2]);double b=atof(v[3]);mt19937_64 g(atoi(v[4]));long cap=atol(v[5]);
 // native: Z^4 modulo space translations. use coords (x1,x2,x3) mod L at each tick t (x4=t-x1-x2-x3); period L in d1-d4,d2-d4,d3-d4
 vector<A4> out;auto id=[&](int t,int a,int d,int e){return ((t*L+(a%L))*L+(d%L))*L+(e%L);};
 for(int t=0;t<=T+6;t++)for(int a=0;a<L;a++)for(int d=0;d<L;d++)for(int e=0;e<L;e++){if(t==T+6)out.push_back({-1,-1,-1,-1});else out.push_back({id(t+1,a+1,d,e),id(t+1,a,d+1,e),id(t+1,a,d,e+1),id(t+1,a,d,e)});}
 uniform_real_distribution<double> U(0,1);int quiet=c>8?atoi(v[8]):0;
 // births: process events in order of a queue; time order kept with longest-chain level computed at the end; events processed in random order
 vector<int> q;size_t n0=out.size();for(size_t i=0;i<n0;i++)if(U(g)<b&&(long)i<(long)(T-quiet)*L*L*L)q.push_back(i);vector<int> tag(n0);for(size_t i=0;i<n0;i++)tag[i]=i/(L*L*L);shuffle(q.begin(),q.end(),g);
 long births=0;bool full=false;size_t lastN=out.size();int TT=T+6;
 auto compact=[&](size_t&z){int N=out.size();vector<int> deg(N,0),lev(N,0),st;for(auto&o:out)for(int w:o)if(w>=0)deg[w]++;for(int i=0;i<N;i++)if(!deg[i])st.push_back(i);for(size_t h=0;h<st.size();h++){int u=st[h];for(int w:out[u])if(w>=0){lev[w]=max(lev[w],lev[u]+1);if(!--deg[w])st.push_back(w);}}
  vector<int> nw(N,-1);int m=0;for(int i=0;i<N;i++)if(lev[i]<=TT)nw[i]=m++;for(int i=0;i<N;i++)if(nw[i]>=0){A4 o;for(int k=0;k<4;k++)o[k]=out[i][k]<0?-1:nw[out[i][k]];out[nw[i]]=o;tag[nw[i]]=0;}out.resize(m);tag.resize(m);
  vector<int> q2;for(size_t i=z+1;i<q.size();i++)if(nw[q[i]]>=0)q2.push_back(nw[q[i]]);shuffle(q2.begin(),q2.end(),g);q.swap(q2);z=(size_t)-1;lastN=m;};
 for(size_t z=0;z<q.size()&&!full;z++){if(out.size()>1.25*lastN){z--;compact(z);continue;}int u0=q[z];int j0=g()%4;int nj=(c>7?atoi(v[7]):1);for(int jj=0;jj<nj;jj++){int j=(j0+jj)%4;if(out[u0][j]<0)continue;births++;vector<int> S{u0};unordered_map<int,int> y;y[u0]=-1;
  for(size_t i=0;i<S.size();i++)for(int k=0;k<4;k++)if(k!=j){int w=out[S[i]][k];if(w>=0&&out[w][j]>=0&&!y.count(w)){y[w]=-1;S.push_back(w);}}
  int base=out.size();for(size_t i=0;i<S.size();i++)y[S[i]]=base+i;
  for(int u:S){A4 o;for(int k=0;k<4;k++){int w=out[u][k];o[k]=(k==j)?w:((w<0||!y.count(w))?-1:y[w]);}out.push_back(o);tag.push_back(tag[u]);if(tag[u]<T-quiet&&U(g)<b)q.push_back(out.size()-1);}
  for(int u:S)if(out[u][j]>=0)out[u][j]=y[u];
  if((long)out.size()>cap)full=true;}}
 {size_t z=q.size();if(!full){q.clear();z=0;}compact(z);}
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

 printf(" rate in 8 windows:");for(int w=0;w<8;w++)printf(" %.3f",rate(w*(T-1)/8,(w+1)*(T-1)/8));puts("");printf(" quarters: %.4f %.4f %.4f %.4f\n",rate(0,T/4),rate(T/4,T/2),rate(T/2,3*T/4),rate(3*T/4,T-1));
 int t0=T-6,band=5;vector<char> P(N);for(int i=0;i<N;i++)P[i]=lev[i]<=t0;double rough=c>6?atof(v[6]):0;
 vector<A4> inn(N,{-1,-1,-1,-1});for(int i=0;i<N;i++)for(int k=0;k<4;k++)if(out[i][k]>=0)inn[out[i][k]][k]=i;
 vector<int> cr(N,0);auto cross=[&](int i){int n=0;if(P[i]){for(int w:out[i])if(w>=0&&!P[w])n++;}else for(int w:inn[i])if(w>=0&&P[w])n++;return n;};for(int i=0;i<N;i++)cr[i]=cross(i);
 vector<int> act;for(int i=0;i<N;i++)if(abs(lev[i]-t0)<=band&&lev[i]<T)act.push_back(i);
 auto flip=[&](int e,bool test,int temp)->bool{ // allowed: all inputs past (to add) or no output past (to remove)
   if(!P[e]){for(int w:inn[e])if(w>=0&&!P[w])return false;for(int w:out[e])if(w<0)return false;}else for(int w:out[e])if(w<0||P[w])return false;
   int nb[9],n=0;nb[n++]=e;for(int w:inn[e])if(w>=0)nb[n++]=w;for(int w:out[e])if(w>=0)nb[n++]=w;int before=0,after=0;double lb=0,la=0;for(int a=0;a<n;a++){before+=cr[nb[a]]>0;if(P[nb[a]])lb+=cr[nb[a]];}
   P[e]^=1;int nw[9];for(int a=0;a<n;a++){nw[a]=cross(nb[a]);after+=nw[a]>0;}
   // cost: cells minus links/2 (0 when every cell has 4 links); links change = change over e's own neighbourhood
   int l0=0,l1=0;{int ii=0,oo=0;for(int w:inn[e])if(w>=0)ii++;for(int w:out[e])if(w>=0)oo++;if(P[e]){l0=ii;l1=oo;}else{l0=oo;l1=ii;}}
   double dc=(after-before)-0.5*(l1-l0);if(test||dc<=1e-9){for(int a=0;a<n;a++)cr[nb[a]]=nw[a];return true;}P[e]^=1;return false;};
 if(rough>0)for(long s=0;s<(long)(rough*act.size());s++)flip(act[g()%act.size()],true,0);
 auto show=[&](const char*nm){vector<int> ks;map<int,int> dh;for(int i=0;i<N;i++)if(cr[i]>0){ks.push_back(i);dh[cr[i]]++;}
  vector<double> B(11,0);int ns=min<int>(600,ks.size());unordered_map<int,int> D;for(int s=0;s<ns;s++){int o=ks[g()%ks.size()];D.clear();D[o]=0;vector<int> Q{o};for(size_t i=0;i<Q.size();i++){int u=Q[i],d=D[u];if(d==8)break;const A4&W=P[u]?out[u]:inn[u];for(int w:W)if(w>=0&&P[w]!=P[u]&&!D.count(w)){D[w]=d+1;Q.push_back(w);}}for(auto&p:D)for(int r=p.second;r<=8;r++)B[r]+=1./ns;}
  printf(" %s: %zu cells, links per cell",nm,ks.size());for(auto&p:dh)printf(" %d:%.3f",p.first,(double)p.second/ks.size());printf(" | within 2,4,6,8 steps %.1f %.1f %.1f %.1f exponent %.2f\n",B[2],B[4],B[6],B[8],log(B[8]/B[4])/log(2.));};
 show("first cut   ");for(int sw=0;sw<400;sw++)for(size_t s=0;s<act.size();s++)flip(act[g()%act.size()],false,0);show("flattest cut");}
