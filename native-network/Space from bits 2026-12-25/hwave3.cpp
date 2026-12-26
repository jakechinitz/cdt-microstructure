#include <bits/stdc++.h>
using namespace std;typedef array<int,4> A4;typedef array<float,3> P3;
int main(int c,char**v){int L=atoi(v[1]),T=atoi(v[2]);double b=atof(v[3]);mt19937_64 g(atoi(v[4]));double lim=atof(v[5]);int TT=T+atoi(v[6]);auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
 vector<A4> out;vector<char> born;vector<P3> pos;uniform_real_distribution<double> U(0,1);auto id=[&](int t,int a,int d,int e){return ((t*L+a%L)*L+d%L)*L+e%L;};auto wr=[&](float x){return x-L*floorf(x/L+.5f);};
 for(int t=0;t<=TT;t++)for(int a=0;a<L;a++)for(int d=0;d<L;d++)for(int e=0;e<L;e++){if(t==TT)out.push_back({-1,-1,-1,-1});else out.push_back({id(t+1,a+1,d,e),id(t+1,a,d+1,e),id(t+1,a,d,e+1),id(t+1,a,d,e)});born.push_back(U(g)<b);pos.push_back({a-t*.25f,d-t*.25f,e-t*.25f});}
 vector<int> lev,ord;auto levels=[&]{int N=out.size();vector<int> deg(N,0);lev.assign(N,0);ord.clear();for(auto&o:out)for(int w:o)if(w>=0)deg[w]++;for(int i=0;i<N;i++)if(!deg[i])ord.push_back(i);for(size_t h=0;h<ord.size();h++){int u=ord[h];for(int w:out[u])if(w>=0){lev[w]=max(lev[w],lev[u]+1);if(!--deg[w])ord.push_back(w);}}};
 auto trim=[&]{levels();int N=out.size();vector<int> nw(N,-1);int m=0;for(int i=0;i<N;i++)if(lev[i]<=TT)nw[i]=m++;for(int i=0;i<N;i++)if(nw[i]>=0){A4 o;for(int k=0;k<4;k++)o[k]=out[i][k]<0?-1:nw[out[i][k]];int z=nw[i];out[z]=o;born[z]=born[i];lev[z]=lev[i];pos[z]=pos[i];}out.resize(m);born.resize(m);lev.resize(m);pos.resize(m);};
 long nb=0;int want=atoi(v[8]);bool fin=false;double lv1=-1,lv2=0;vector<int> st,yy;int stamp=0;bool late=false;size_t last=out.size();levels();
 while(!late){vector<int> q;for(size_t i=0;i<out.size();i++)if(born[i])q.push_back(i);if(q.empty())break;sort(q.begin(),q.end(),[&](int a,int d){return lev[a]<lev[d];});
  for(size_t z=0;z<q.size();z++){if(nb>=want){fin=true;break;}if(out.size()>1.15*last+2000)break;if(el()>lim){late=true;break;}int u0=q[z];born[u0]=0;nb++;if(lv1<0)lv1=lev[u0];lv2=max(lv2,(double)lev[u0]);int j0=g()%4;
   for(int jj=0;jj<4;jj++){int j=(j0+jj)%4;if(out[u0][j]<0)continue;st.resize(out.size(),0);yy.resize(out.size(),0);stamp++;vector<int> S{u0};st[u0]=stamp;
    for(size_t i=0;i<S.size();i++)for(int k=0;k<4;k++)if(k!=j){int w=out[S[i]][k];if(w>=0&&out[w][j]>=0&&st[w]!=stamp){st[w]=stamp;S.push_back(w);}}
    int base=out.size();for(size_t i=0;i<S.size();i++)yy[S[i]]=base+i;
    for(int u:S){A4 o;for(int k=0;k<4;k++){int w=out[u][k];o[k]=k==j?w:(w<0||st[w]!=stamp?-1:yy[w]);}P3 p;for(int a=0;a<3;a++)p[a]=pos[u][a]+.5f*wr(pos[out[u][j]][a]-pos[u][a]);out.push_back(o);pos.push_back(p);born.push_back(U(g)<b);}
    for(int u:S)out[u][j]=yy[u];}}
  trim();last=out.size();if(fin)break;}

 int N=out.size();levels();int n=L+nb;typedef complex<float> C;
 // final layer: events at level T, labels by walking
 long cnt=0;int o0=-1;for(int i=0;i<N;i++)if(lev[i]==T){cnt++;o0=i;}
 bool good=cnt==(long)n*n*n;vector<int> lab;vector<int> Q;
 if(good){vector<A4> inn(N,{-1,-1,-1,-1});for(int i=0;i<N;i++)for(int k=0;k<4;k++)if(out[i][k]>=0)inn[out[i][k]][k]=i;lab.assign(N,-1);lab[o0]=0;Q.push_back(o0);
  for(size_t z=0;z<Q.size()&&good;z++){int u=Q[z],l=lab[u],a=l/(n*n),d=l/n%n,e=l%n;for(int j=0;j<4&&good;j++){int w=out[u][j];if(w<0||lev[w]!=T+1){good=false;break;}for(int k=0;k<4;k++)if(k!=j){int x=inn[w][k];if(x<0||lev[x]!=T){good=false;break;}int c3[4]={a,d,e,0};c3[j]++;c3[k]--;int nl=((c3[0]+n)%n*n+(c3[1]+n)%n)*n+(c3[2]+n)%n;if(lab[x]<0){lab[x]=nl;Q.push_back(x);}else if(lab[x]!=nl){good=false;break;}}}}
  if((long)Q.size()!=cnt)good=false;}
 printf("L %d -> %d births %ld between ticks %.0f and %.0f, rate h %.4f, events %d, %s %.0fs\n",L,n,nb,lv1,lv2,lv2>lv1?log((double)n/L)/(lv2-lv1):0.,N,good?"healed":"NOT HEALED",el());if(!good)return 1;
 // waves
 ifstream f(v[9]);int nm;f>>nm;vector<complex<double>> S(16);for(auto&x:S){double r,i;f>>r>>i;x={r,i};}C s[4][4];for(int i=0;i<4;i++)for(int j=0;j<4;j++)s[i][j]=C(S[4*i+j]);
 int mode=atoi(v[10]);vector<vector<C>> iso(16,vector<C>(16));{ifstream fi("iso.txt");for(auto&M:iso)for(auto&x:M){double r,i;fi>>r>>i;x=C(r,i);}}
 vector<A4> in2(N,{-1,-1,-1,-1});for(int i=0;i<N;i++)for(int k=0;k<4;k++)if(out[i][k]>=0)in2[out[i][k]][k]=i;
 FILE*g2=fopen(v[7],"wb");int hd[2]={n,nm};fwrite(hd,4,2,g2);vector<int> od;for(int u:ord)if(lev[u]<=T)od.push_back(u);
 for(int m=0;m<nm;m++){int q[3];f>>q[0]>>q[1]>>q[2];C A[4];for(int j=0;j<4;j++){double r,i;f>>r>>i;A[j]=C(r,i);}
  vector<array<C,4>> am(N);for(auto&x:am)x={C(0),C(0),C(0),C(0)};double nr=1/sqrt((double)L*L*L);
  for(int i=0;i<L*L*L;i++){double ph=2*M_PI*(q[0]*(i/(L*L))+q[1]*(i/L%L)+q[2]*(i%L))/L;C e(cos(ph)*nr,sin(ph)*nr);for(int j=0;j<4;j++)am[i][j]=A[j]*e;}
  vector<C> F((size_t)n*n*n*4);vector<char> have(N,0);if(mode){for(int i=0;i<N;i++)for(int k=0;k<4;k++)if(out[i][k]>=0)have[out[i][k]]|=1<<k;}
  vector<A4> cc;vector<array<float,4>> wt;if(mode>2){cc.assign(N,{0,0,0,0});wt.assign(N,{1,1,1,1});for(int u:od)if(!(u<L*L*L&&lev[u]==0)&&have[u]&&have[u]!=15)for(int k=0;k<4;k++)if(!(have[u]>>k&1))for(int j=0;j<4;j++)if(have[u]>>j&1)cc[in2[u][j]][k]++;}
  double Wsum=0;for(int u:od){if(mode&&have[u]!=15&&!(u<L*L*L&&lev[u]==0)&&have[u]){
    if(mode>2){for(int k=0;k<4;k++)if(!(have[u]>>k&1)){C x(0);int c0=0;double cn=0,ww=0;for(int j=0;j<4;j++)if(have[u]>>j&1){int q=in2[u][j];x+=am[q][k];c0++;double sh=wt[q][k]/(1.+cc[q][k]);ww+=sh;cn+=sh*norm(am[q][k]);}x/=(float)c0;am[u][k]=x;wt[u][k]=mode==4?ww:(norm(x)>1e-20?cn/norm(x):ww);}}
    else if(mode==2){for(int k=0;k<4;k++)if(!(have[u]>>k&1)){C x(0);int c0=0;for(int j=0;j<4;j++)if(have[u]>>j&1){x+=am[in2[u][j]][k];c0++;}am[u][k]=x/(float)c0;}}
    else{const auto&M=iso[have[u]];array<C,4> x;for(int j=0;j<4;j++){x[j]=C(0);for(int k=0;k<4;k++)x[j]+=M[4*j+k]*am[u][k];}
      if(lev[u]<T){for(int j=0;j<4;j++){int w=out[u][j];if(w>=0)am[w][j]=x[j];}continue;}}}
   float WO=1;if(mode>2&&lev[u]<T){double s1=0,s2=0,s3=0;for(int k=0;k<4;k++){double ww=wt[u][k]/(1.+cc[u][k]),n2=norm(am[u][k]);s1+=ww;s2+=ww*n2;s3+=n2;}WO=mode==4?s1/4:(s3>1e-20?s2/s3:s1/4);}
   if(mode>2&&lev[u]==T){for(int j=0;j<4;j++){F[4*(size_t)lab[u]+j]=am[u][j]*sqrtf(wt[u][j]);Wsum+=wt[u][j];}continue;}
   if(lev[u]==T){for(int j=0;j<4;j++)F[4*(size_t)lab[u]+j]=am[u][j];continue;}for(int j=0;j<4;j++){C x(0);for(int k=0;k<4;k++)x+=s[j][k]*am[u][k];int w=out[u][j];if(w>=0){am[w][j]=x;if(mode>2)wt[w][j]=WO;}}}
  if(mode>2&&m==0)printf("weight kept %.6f\n",Wsum/(4.*L*L*L));
  fwrite(F.data(),sizeof(C),F.size(),g2);}
 fclose(g2);}
