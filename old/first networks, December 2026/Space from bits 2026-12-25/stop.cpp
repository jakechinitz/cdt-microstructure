#include <bits/stdc++.h>
using namespace std;typedef array<int,4> A4;
int main(int c,char**v){int L=atoi(v[1]),T=atoi(v[2]);double b=atof(v[3]);mt19937_64 g(atoi(v[4]));int TT=T+atoi(v[6]);double lim=atof(v[5]);int tb=atoi(v[7]);auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
 vector<A4> out;vector<char> born;uniform_real_distribution<double> U(0,1);auto id=[&](int t,int a,int d,int e){return ((t*L+a%L)*L+d%L)*L+e%L;};
 for(int t=0;t<=TT;t++)for(int a=0;a<L;a++)for(int d=0;d<L;d++)for(int e=0;e<L;e++){if(t==TT)out.push_back({-1,-1,-1,-1});else out.push_back({id(t+1,a+1,d,e),id(t+1,a,d+1,e),id(t+1,a,d,e+1),id(t+1,a,d,e)});born.push_back(t<=tb&&U(g)<b);}
 vector<int> lev,ord;auto levels=[&]{int N=out.size();vector<int> deg(N,0);lev.assign(N,0);ord.clear();ord.reserve(N);for(auto&o:out)for(int w:o)if(w>=0)deg[w]++;for(int i=0;i<N;i++)if(!deg[i])ord.push_back(i);for(size_t h=0;h<ord.size();h++){int u=ord[h];for(int w:out[u])if(w>=0){lev[w]=max(lev[w],lev[u]+1);if(!--deg[w])ord.push_back(w);}}};
 auto trim=[&]{levels();int N=out.size();vector<int> nw(N,-1);int m=0;for(int i=0;i<N;i++)if(lev[i]<=TT)nw[i]=m++;for(int i=0;i<N;i++)if(nw[i]>=0){A4 o;for(int k=0;k<4;k++)o[k]=out[i][k]<0?-1:nw[out[i][k]];out[nw[i]]=o;born[nw[i]]=born[i];lev[nw[i]]=lev[i];}out.resize(m);born.resize(m);lev.resize(m);};
 // earliest births first, so that nothing late is copied and thrown away
 long nb=0;vector<int> st,yy;int stamp=0;bool late=false;size_t last=out.size();levels();
 while(!late){vector<int> q;for(size_t i=0;i<out.size();i++)if(born[i])q.push_back(i);if(q.empty())break;sort(q.begin(),q.end(),[&](int a,int d){return lev[a]<lev[d];});
  size_t z=0;for(;z<q.size();z++){if(out.size()>1.15*last+2000)break;if(el()>lim){late=true;break;}int u0=q[z];born[u0]=0;nb++;int j0=g()%4;
   for(int jj=0;jj<4;jj++){int j=(j0+jj)%4;if(out[u0][j]<0)continue;st.resize(out.size(),0);yy.resize(out.size(),0);stamp++;vector<int> S{u0};st[u0]=stamp;
    for(size_t i=0;i<S.size();i++)for(int k=0;k<4;k++)if(k!=j){int w=out[S[i]][k];if(w>=0&&out[w][j]>=0&&st[w]!=stamp){st[w]=stamp;S.push_back(w);}}
    int base=out.size();for(size_t i=0;i<S.size();i++)yy[S[i]]=base+i;
    for(int u:S){A4 o;for(int k=0;k<4;k++){int w=out[u][k];o[k]=k==j?w:(w<0||st[w]!=stamp?-1:yy[w]);}out.push_back(o);born.push_back(lev[min((size_t)u,lev.size()-1)]<=tb&&(size_t)u<lev.size()&&U(g)<b);}
    for(int u:S)out[u][j]=yy[u];}}
  trim();last=out.size();}
 int N=out.size();levels();vector<double> K(T+1,0);for(int i=0;i<N;i++)for(int w:out[i])if(w>=0)for(int t=lev[i];t<min(lev[w],T+1);t++)K[t]+=.25;
 double Vf=pow(L+nb,3);printf("L %d births %ld stop at tick %d events %d %s %.1fs final box %.0f\n t:V/V0",L,nb,tb,N,late?"WAITING":"all done",el(),Vf);for(int s=0;s<=T;s+=max(1,T/14))printf(" %d:%.1f",s,K[s]/K[0]);printf("\n V'' (per 5 ticks, in units of births):");for(int s=5;s+10<=T;s+=5)printf(" %d:%.2f[%.0f%%]",s+5,(K[s+10]-2*K[s+5]+K[s])/25/nb,100*K[s+5]/Vf);puts("");}
