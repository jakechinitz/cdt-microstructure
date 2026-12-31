#include "boundary2.cpp"
#include <map>
using E=std::array<int32_t,2>;
using Face=std::array<int32_t,4>;
struct Plan{
    std::vector<int32_t> star;
    std::vector<E> L,R;
    std::vector<P5> pieces;
    int a,b,c,d;
};
static bool plan(T&t,int a,int b,int c,Plan& s) {
    s.a=a;s.b=b;s.c=c;s.d=-1;s.L.clear();s.R.clear();s.pieces.clear();
    int32_t edge[2]={a,b};if(t.vinc[a].size()>t.vinc[b].size())std::swap(edge[0],edge[1]);
    t.common(edge,2,s.star);
    if(s.star.size()<6 || s.star.size()%2)return false;
    int possible[3];int len=-1;
    for(int p:s.star){
        if(t.contains(p,c)){
            E uv;int k=0;
            for(int i:t.pv[p])if(i!=a && i!=b && i!=c)uv[k++]=i;
            s.L.push_back(uv);
        }else if(len<0){
            len=0;for(int i:t.pv[p])if(i!=a && i!=b)possible[len++]=i;
        }else{
            for(int i=len-1;i>=0;--i)if(!t.contains(p,possible[i]))possible[i]=possible[--len];
            if(len==0)return false;
        }
    }
    if(len!=1||s.L.size()*2!=s.star.size())return false;
    int d=s.d=possible[0];
    if(!((t.vtime[a]==t.vtime[c]&&t.vtime[b]==t.vtime[d])||(t.vtime[a]==t.vtime[d]&&t.vtime[b]==t.vtime[c])))return false;
    if(t.has_edge(c,d))return false;
    for(int p:s.star)if(t.contains(p,d)){
        E uv;int k=0;
        for(int i:t.pv[p])if(i!=a&&i!=b&&i!=d)uv[k++]=i;
        s.R.push_back(uv);
    }
    std::sort(s.L.begin(),s.L.end());std::sort(s.R.begin(),s.R.end());
    if(s.L!=s.R||std::adjacent_find(s.L.begin(),s.L.end())!=s.L.end())return false;
    // Ring must be a single simple cycle.
    int start=s.L[0][0],cur=s.L[0][1],prev=start;
    for(size_t m=1;m<s.L.size();m++){
        if(cur==start)return false;
        int next=-1;
        for(auto e:s.L)if(e[0]==cur||e[1]==cur) {
            int j=e[0]==cur?e[1]:e[0];
            if(j==prev)continue;
            if(next!=-1)return false;
            next=j;
        }
        if(next<0)return false;
        prev=cur;cur=next;
    }
    if(cur!=start)return false;
    for(auto e:s.L)for(int w:{a,b}){
        P5 q={c,d,w,e[0],e[1]};
        if(!t.cdt_ok(q.data()))return false;
        s.pieces.push_back(q);
    }
    return true;
}
static Face face(T&t,int p,int i) {
    Face f;int k=0;for(int l=0;l<5;l++)if(i!=l)f[k++]=t.pv[p][l];return f;
}
static void apply(T&t,Plan&s){
    I a=t.n41,b=t.n32,n=t.N0();
    std::map<Face,E> ext,open;
    for(int p:s.star)for(int k=0;k<5;k++){
        int v=t.pv[p][k];if(v==s.a||v==s.b)
            require(ext.emplace(face(t,p,k),E{p,t.pn[p][k]}).second);
    }
    std::vector<int32_t> news;
    for(auto& q:s.pieces){
        int p=t.add_pentachoron(q.data());news.push_back(p);
        for(int k=0;k<5;k++){
            auto f=face(t,p,k);auto it=ext.find(f);
            if(it!=ext.end()){
                auto info=it->second;t.pn[p][k]=info[1];
                require(t.back_rewire(info[1],info[0],p));ext.erase(it);
            }else{
                auto pair=open.emplace(f,E{p,k});
                if(!pair.second){
                    auto target=pair.first->second;
                    t.pn[p][k]=target[0];t.pn[target[0]][target[1]]=p;open.erase(pair.first);
                }
            }
        }
    }
    require(open.empty()&&ext.empty());
    for(int p:s.star)t.remove_pentachoron(p);
    require(t.n41==a&&t.n32==b&&t.N0()==n&&t.passes_filters(news,2,true));
}
API int batch(State*x,int ns,int nt,unsigned long long seed,I* events){
  try{
    auto&t=x->a;Rng g(seed);Plan s;int count=0;
    for(int j=0;j<ns+nt;j++){
        int p=t.pent_bag.pick(g);int idx[3],vs[5],n=0;
        if(j<ns){
            auto row=t.pv[p];int time=t.vtime[row[0]],z=0;
            for(int i:row)z+=t.vtime[i]==time;
            if(z==4||z==1){
                for(int i:row)if((t.vtime[i]==time)==(z==4))vs[n++]=i;
            }
            if(n!=4||t.vtime[vs[0]]==0)continue;
        }else{for(int i:t.pv[p])vs[n++]=i;}
        g.choice(n,3,idx);
        int a=vs[idx[0]],b=vs[idx[1]],c=vs[idx[2]];
        if(j>=ns && t.vtime[a]==t.vtime[b])continue;
        if(!plan(t,a,b,c,s))continue;
        *events++=j;for(int v:{a,b,c,s.d})*events++=t.vkey[v];
        apply(t,s);++count;
    }
    return count;
  }catch(...){return -1;}
}
API int force(State*x,I ka,I kb,I kc){
  try{
    auto&t=x->a;int a=-1,b=-1,c=-1;
    for(int i:t.vert_bag.items){
        if(t.vkey[i]==ka)a=i;
        if(t.vkey[i]==kb)b=i;
        if(t.vkey[i]==kc)c=i;
    }
    if(a<0||b<0||c<0||a==b||b==c||a==c||(!t.vtime[a]&&!t.vtime[b]))return 0;
    Plan s;if(!plan(t,a,b,c,s))return 0;apply(t,s);return 1;
  }catch(...){return -1;}
}
