// 4-coloured 3-spheres, moves = swap a ball in the 16-cell boundary for the rest. Cooled towards "4 next, 4 previous".
#include <bits/stdc++.h>
using namespace std;typedef unsigned long long u64;typedef array<int,4> Q;mt19937_64 rg;double U(){return (rg()>>11)*0x1p-53;}
vector<char> sh(65536,0);
bool canadd(int S,int m){bool any=false;int adj=0;for(int i=0;i<4;i++)if(S>>(m^(1<<i))&1)adj|=1<<i;if(!adj||adj==15)return false;for(int u=0;u<16;u++)if(S>>u&1&&!((m^u)&adj))return false;return true;}
vector<Q> T;unordered_map<u64,int> id;unordered_map<u64,int> fc;vector<vector<int>> st[4];vector<int> fr[4];int nv[4];
u64 kt(const Q&q){u64 k=0;for(int c=0;c<4;c++)k=k*4096+q[c]+1;return k;}
u64 kf(const Q&q,int sub){u64 k=0;for(int c=0;c<4;c++)k=k*4096+((sub>>c&1)?q[c]+1:0);return k;}
int deg[4][4096][4];
void add(const Q&q){id[kt(q)]=T.size();T.push_back(q);for(int s=1;s<15;s++)if(fc[kf(q,s)]++==0&&__builtin_popcount(s)==2){int a=__builtin_ctz(s),b=31-__builtin_clz(s);deg[a][q[a]][b]++;deg[b][q[b]][a]++;}}
void del(const Q&q){int i=id[kt(q)];id.erase(kt(q));if(i!=(int)T.size()-1){T[i]=T.back();id[kt(T[i])]=i;}T.pop_back();for(int s=1;s<15;s++){auto it=fc.find(kf(q,s));if(--it->second==0){fc.erase(it);if(__builtin_popcount(s)==2){int a=__builtin_ctz(s),b=31-__builtin_clz(s);deg[a][q[a]][b]--;deg[b][q[b]][a]--;}}}}
int cost1(int c,int v){int a=deg[c][v][(c+1)%4],b=deg[c][v][(c+3)%4];if(!a&&!b)return 0;return (a-4)*(a-4)+(b-4)*(b-4);}
int main(int ac,char**av){int N=atoi(av[1]);double secs=atof(av[2]);rg.seed(atoi(av[3]));
  {vector<int> todo;for(int m=0;m<16;m++){sh[1<<m]=1;todo.push_back(1<<m);}while(todo.size()){int S=todo.back();todo.pop_back();for(int m=0;m<16;m++)if(!(S>>m&1)&&canadd(S,m)){int R=S|1<<m;if(!sh[R]){sh[R]=1;todo.push_back(R);}}}}
  for(int c=0;c<4;c++)for(int v=4094;v>=0;v--)fr[c].push_back(v);auto newv=[&](int c){int v=fr[c].back();return v;};
  for(int i=0;i<8;i++)for(int j=0;j<8;j++){int a=i,b=(i+1)%8,x=j,y=(j+1)%8;Q q;if(a%2)swap(a,b);if(x%2)swap(x,y);q[0]=a/2;q[2]=b/2;q[1]=x/2;q[3]=y/2;add(q);}
  for(int c=0;c<4;c++){fr[c].erase(remove_if(fr[c].begin(),fr[c].end(),[](int v){return v<4;}),fr[c].end());nv[c]=4;}
  int cst=0,V=16;double mu=1.;auto tot=[&](int C,int V,const int*n){double s=C;for(int c=0;c<4;c++)s+=mu*(n[c]-N)*(n[c]-N);return s;};
  auto t0=chrono::steady_clock::now();long it=0,acc=0,found=0;int best=1e9;double Tm=2;set<vector<int>> kinds;
  while(true){it++;if(it%256==0){double e=chrono::duration<double>(chrono::steady_clock::now()-t0).count();if(e>secs)break;double ph=fmod(e,secs/2)/(secs/2);Tm=5*pow(.06,ph);}
    Q a=T[rg()%T.size()],b;bool isnew[4]={0};for(int c=0;c<4;c++){double u=U();if(u<.12){b[c]=newv(c);isnew[c]=true;}else{ // across face c
        // find the other tetrahedron on the face: try walking stars through fc is costly, so scan
        b[c]=-1;}}
    static vector<int> dummy;for(int c=0;c<4;c++)if(b[c]<0){int k=-1;for(size_t i=0;i<T.size();i++){const Q&q=T[i];if(q[c]!=a[c]&&q[(c+1)%4]==a[(c+1)%4]&&q[(c+2)%4]==a[(c+2)%4]&&q[(c+3)%4]==a[(c+3)%4]){k=q[c];break;}}b[c]=k;}
    int D=0;for(int m=0;m<16;m++){Q q;for(int c=0;c<4;c++)q[c]=(m>>c&1)?b[c]:a[c];if(id.count(kt(q)))D|=1<<m;}int C=65535^D;if(!C||!sh[D]||!sh[C])continue;
    bool ok=true;for(int s=1;s<15&&ok;s++)for(int m=0;m<16&&ok;m++){if(m&~s)continue;bool inD=false,inC=false;for(int x=0;x<16;x++)if((x&s)==m){if(D>>x&1)inD=true;else inC=true;}if(inC&&!inD){Q q;for(int c=0;c<4;c++)q[c]=(m>>c&1)?b[c]:a[c];if(fc.count(kf(q,s)))ok=false;}}
    if(!ok)continue;auto loc=[&](){int s=0;for(int c=0;c<4;c++)s+=cost1(c,a[c])+cost1(c,b[c]);return s;};int c0=loc();int n2[4];copy(nv,nv+4,n2);
    auto apply=[&](int out,int in){for(int m=0;m<16;m++)if(out>>m&1){Q q;for(int c=0;c<4;c++)q[c]=(m>>c&1)?b[c]:a[c];del(q);}for(int m=0;m<16;m++)if(in>>m&1){Q q;for(int c=0;c<4;c++)q[c]=(m>>c&1)?b[c]:a[c];add(q);}};
    auto alive=[&](int c,int v){Q q={0,0,0,0};q[c]=v;return fc.count(kf(q,1<<c))>0;};bool wa[4],wb[4];for(int c=0;c<4;c++)wa[c]=alive(c,a[c]),wb[c]=alive(c,b[c]);
    apply(D,C);int c1=loc();for(int c=0;c<4;c++)n2[c]+=(alive(c,a[c])-wa[c])+(alive(c,b[c])-wb[c]);double d=tot(cst+c1-c0,0,n2)-tot(cst,0,nv);
    if(d>0&&U()>exp(-d/Tm)){apply(C,D);continue;}
    acc++;cst+=c1-c0;for(int c=0;c<4;c++){bool na=alive(c,a[c]),nb=alive(c,b[c]);if(wa[c]&&!na)fr[c].push_back(a[c]);if(wb[c]&&!nb)fr[c].push_back(b[c]);if(!wb[c]&&nb)fr[c].erase(find(fr[c].begin(),fr[c].end(),b[c]));}copy(n2,n2+4,nv);
    if(nv[0]==N&&nv[1]==N&&nv[2]==N&&nv[3]==N){best=min(best,cst);if(cst==0){vector<int> k;for(int c=0;c<4;c++)for(int v=0;v<4096;v++)if(deg[c][v][(c+1)%4])k.push_back(deg[c][v][(c+2)%4]);sort(k.begin(),k.end());k.push_back(T.size());if(kinds.insert(k).second&&kinds.size()<=3){printf("  N %d FOUND cells %zu, opposite-colour neighbours:",N,T.size());map<int,int> h;for(size_t i=0;i+1<k.size();i++)h[k[i]]++;for(auto&x:h)printf(" %d x%d",x.first,x.second);puts("");string f="web_"+to_string(N)+"_"+to_string(kinds.size())+".txt";FILE*o=fopen(f.c_str(),"w");for(auto&q:T)fprintf(o,"%d %d %d %d\n",q[0],q[1],q[2],q[3]);fclose(o);}found++;}}}
  printf("N %d corners per colour: tries %ld accepted %ld | lowest miss at that size %d | hits %ld, different kinds %zu\n",N,it,acc,best,found,kinds.size());}
