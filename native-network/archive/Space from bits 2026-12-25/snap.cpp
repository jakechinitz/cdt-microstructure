#include <bits/stdc++.h>
using namespace std;typedef array<int,4> A4;typedef array<float,3> P3;
int main(int c,char**v){int L=atoi(v[1]),T=atoi(v[2]);double b=atof(v[3]);mt19937_64 g(atoi(v[4]));double lim=atof(v[5]);int TT=T+atoi(v[6]);auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
 vector<A4> out;vector<char> born;vector<P3> pos;uniform_real_distribution<double> U(0,1);auto id=[&](int t,int a,int d,int e){return ((t*L+a%L)*L+d%L)*L+e%L;};auto wr=[&](float x){return x-L*floorf(x/L+.5f);};
 for(int t=0;t<=TT;t++)for(int a=0;a<L;a++)for(int d=0;d<L;d++)for(int e=0;e<L;e++){if(t==TT)out.push_back({-1,-1,-1,-1});else out.push_back({id(t+1,a+1,d,e),id(t+1,a,d+1,e),id(t+1,a,d,e+1),id(t+1,a,d,e)});born.push_back(U(g)<b);pos.push_back({a-t*.25f,d-t*.25f,e-t*.25f});}
 vector<int> lev,ord;auto levels=[&]{int N=out.size();vector<int> deg(N,0);lev.assign(N,0);ord.clear();for(auto&o:out)for(int w:o)if(w>=0)deg[w]++;for(int i=0;i<N;i++)if(!deg[i])ord.push_back(i);for(size_t h=0;h<ord.size();h++){int u=ord[h];for(int w:out[u])if(w>=0){lev[w]=max(lev[w],lev[u]+1);if(!--deg[w])ord.push_back(w);}}};
 auto trim=[&]{levels();int N=out.size();vector<int> nw(N,-1);int m=0;for(int i=0;i<N;i++)if(lev[i]<=TT)nw[i]=m++;for(int i=0;i<N;i++)if(nw[i]>=0){A4 o;for(int k=0;k<4;k++)o[k]=out[i][k]<0?-1:nw[out[i][k]];int z=nw[i];out[z]=o;born[z]=born[i];lev[z]=lev[i];pos[z]=pos[i];}out.resize(m);born.resize(m);lev.resize(m);pos.resize(m);};
 long nb=0;vector<int> st,yy;int stamp=0;bool late=false;size_t last=out.size();levels();
 while(!late){vector<int> q;for(size_t i=0;i<out.size();i++)if(born[i])q.push_back(i);if(q.empty())break;sort(q.begin(),q.end(),[&](int a,int d){return lev[a]<lev[d];});
  for(size_t z=0;z<q.size();z++){if(out.size()>1.15*last+2000)break;if(el()>lim){late=true;break;}int u0=q[z];born[u0]=0;nb++;int j0=g()%4;
   for(int jj=0;jj<4;jj++){int j=(j0+jj)%4;if(out[u0][j]<0)continue;st.resize(out.size(),0);yy.resize(out.size(),0);stamp++;vector<int> S{u0};st[u0]=stamp;
    for(size_t i=0;i<S.size();i++)for(int k=0;k<4;k++)if(k!=j){int w=out[S[i]][k];if(w>=0&&out[w][j]>=0&&st[w]!=stamp){st[w]=stamp;S.push_back(w);}}
    int base=out.size();for(size_t i=0;i<S.size();i++)yy[S[i]]=base+i;
    for(int u:S){A4 o;for(int k=0;k<4;k++){int w=out[u][k];o[k]=k==j?w:(w<0||st[w]!=stamp?-1:yy[w]);}P3 p;for(int a=0;a<3;a++)p[a]=pos[u][a]+.5f*wr(pos[out[u][j]][a]-pos[u][a]);out.push_back(o);pos.push_back(p);born.push_back(U(g)<b);}
    for(int u:S)out[u][j]=yy[u];}}
  trim();last=out.size();}
 int N=out.size();levels();auto wid=[&](int t){double s=0;for(int i=0;i<N;i++)if(lev[i]<=t)for(int w:out[i])if(w>=0&&lev[w]>t)s+=.25;return cbrt(s);};double w1=wid(T-10),w2=wid(T);
 vector<char> P(N);for(int i=0;i<N;i++)P[i]=lev[i]<=T;vector<A4> inn(N,{-1,-1,-1,-1});for(int i=0;i<N;i++)for(int k=0;k<4;k++)if(out[i][k]>=0)inn[out[i][k]][k]=i;
 vector<int> cr(N,0);auto cross=[&](int i){int n=0;if(P[i]){for(int w:out[i])if(w>=0&&!P[w])n++;}else for(int w:inn[i])if(w>=0&&P[w])n++;return n;};for(int i=0;i<N;i++)cr[i]=cross(i);
 vector<int> act;for(int i=0;i<N;i++)if(abs(lev[i]-T)<=4)act.push_back(i);
 auto flip=[&](int e){if(!P[e]){for(int w:inn[e])if(w>=0&&!P[w])return;for(int w:out[e])if(w<0)return;}else for(int w:out[e])if(w<0||P[w])return;int nbh[9],n=0;nbh[n++]=e;int ii=0,oo=0;for(int w:inn[e])if(w>=0)nbh[n++]=w,ii++;for(int w:out[e])if(w>=0)nbh[n++]=w,oo++;int bf=0,af=0,nw[9];for(int a=0;a<n;a++)bf+=cr[nbh[a]]>0;P[e]^=1;for(int a=0;a<n;a++){nw[a]=cross(nbh[a]);af+=nw[a]>0;}int dl=P[e]?oo-ii:ii-oo;if((af-bf)-.5*dl<=1e-9)for(int a=0;a<n;a++)cr[nbh[a]]=nw[a];else P[e]^=1;};
 int sw=0;for(;sw<120&&el()<lim+8;sw++)for(size_t s=0;s<act.size();s++)flip(act[g()%act.size()]);
 vector<int> nm(N,-1);int m=0;long four=0;vector<double> X;vector<int> E;for(int i=0;i<N;i++)if(cr[i]>0){nm[i]=m++;four+=cr[i]==4;for(int a=0;a<3;a++)X.push_back(pos[i][a]);}
 for(int i=0;i<N;i++)if(P[i])for(int w:out[i])if(w>=0&&!P[w]){E.push_back(nm[i]);E.push_back(nm[w]);}
 FILE*f=fopen(v[7],"wb");double hd[8]={(double)m,(double)E.size()/2,(double)L,b,log(w2/w1)/10,w2,(double)four/m,(double)late};fwrite(hd,8,8,f);fwrite(X.data(),8,X.size(),f);fwrite(E.data(),4,E.size(),f);fclose(f);
 printf("b %.2g births %ld events %d%s width %.1f h %.4f cells %d four links %.2f sweeps %d %.0fs\n",b,nb,N,late?" WAITING":"",w2,hd[4],m,hd[6],sw,el());}
