// H geometry only. No changes to the source of any move, filter, or proposal.
#include "triangulation.hpp"
#include "checks.hpp"
#include <cstring>
#include <memory>
using namespace cdt;
using I=long long;
using T=Triangulation;
#define API extern "C" __declspec(dllexport)
static void require(bool ok){if(!ok)throw std::runtime_error("invalid geometry");}
struct State{T a,b;};
API State* init(const I* hdr,const I* vertices,const I* pieces){
 try{
    auto x=std::make_unique<State>();auto& t=x->a;
    t.K=hdr[0];t.next_vid=hdr[1];t.next_pid=hdr[2];
    require(t.K>2 && hdr[3]>0 && hdr[4]>0);
    for(I k=0;k<hdr[3];++k){
        require(vertices[2*k]>=0 && vertices[2*k]<hdr[1] && vertices[2*k+1]>=0 && vertices[2*k+1]<t.K);
        require(t.new_vertex_with_key(vertices[2*k+1],vertices[2*k])==k);
    }
    for(I k=0;k<hdr[4];++k){
        const I* row=pieces+11*k;
        require(row[0]>=0 && row[0]<hdr[2]);
        int32_t vs[5];for(int i=0;i<5;++i){
            require(row[1+i]>=0 && row[1+i]<hdr[3] && row[6+i]>=0 && row[6+i]<hdr[4]);
            vs[i]=row[1+i];
            if(i)require(t.vkey[vs[i]]>t.vkey[vs[i-1]]);
        }
        require(t.add_pentachoron_with_key(vs,row[0])==k);
        for(int i=0;i<5;++i)t.pn[k][i]=row[6+i];
    }
    // add_pentachoron first sets bag order by first incidence. Restore the
    // explicitly serialized order as in checkpoint.cpp before drawing sites.
    require(t.N0()==hdr[3]);
    for(auto k:t.vert_bag.items)t.vbagpos[k]=-1;
    t.vert_bag.items.clear();
    for(int32_t k=0;k<hdr[3];++k)t.vert_bag.add(k);
    require(t.nother==0);return x.release();
 }catch(...){return nullptr;}
}
API void destroy(State*x){delete x;}
API void counts(State*x,I*h){
 auto& t=x->a;
 h[0]=t.K; h[1]=t.next_vid; h[2]=t.next_pid; h[3]=t.N0();h[4]=t.N4();
 h[5]=t.n41; h[6]=t.n32;
}
API int save_arrays(State*x,I*v,I*p){
 try{
    auto&t=x->a;
    for(auto k:t.vert_bag.items){*v++=t.vkey[k];*v++=t.vtime[k];}
    for(auto k:t.pent_bag.items){
        *p++=t.pkey[k];
        for(auto q:t.pv[k])*p++=t.vbagpos[q];
        for(auto q:t.pn[k])*p++=t.pbagpos.at(q);
    }
    return 1;
 }catch(...){return 0;}
}
API int audit(State*x,int links){
 try{
    auto&t=x->a;auto v=verify(t,links!=0);auto f=causal_slice_report(t);
    return v.ok && v.running_counts_match && v.gluing.connected && v.gluing.is_simplicial
        && !v.euler_char && !f.bad_triangles && !f.same_side && (!links||(v.links_checked&&!v.link_failures));
 }catch(...){return 0;}
}
API int features(State*x,I*out){
 try{
    auto&t=x->a;auto p=volume_profile(t);
    for(auto v:t.vert_bag.items){
        int i=t.vtime[v];out[i]++;out[t.K+i]=std::max(out[t.K+i],(I)t.vinc[v].size());
    }
    for(int i=0;i<t.K;i++)out[2*t.K+i]=p.at(i);
    return 1;
 }catch(...){return 0;}
}
// Only gate-off/no-marker live fields are needed. Bag positions point to the
// destination's own vectors. RNGs are external and never rolled back.
static void copy_state(T&d,const T&s){
    require(!s.markers_on&&!s.on_remove&&!s.dry_);
    d.K=s.K;d.pv=s.pv;d.pn=s.pn;d.pkey=s.pkey;d.pbagpos=s.pbagpos;d.pfree=s.pfree;d.pent_bag.items=s.pent_bag.items;
    d.vtime=s.vtime;d.vkey=s.vkey;d.vinc=s.vinc;d.vbagpos=s.vbagpos;d.valloc=s.valloc;d.vfree=s.vfree;d.vert_bag.items=s.vert_bag.items;
    d.theta=s.theta;d.has_theta=s.has_theta;d.uncertain=s.uncertain;d.next_pid=s.next_pid;d.next_vid=s.next_vid;
    d.n41=s.n41;d.n32=s.n32;d.nother=s.nother;
}
API int backup(State*x,int restore){
 try{
    if(restore){require(x->b.K>2);copy_state(x->a,x->b);}else copy_state(x->b,x->a);
    return 1;
 }catch(...){return 0;}
}
API int step(State*x,I attempts,const double*c,unsigned long long seed,const char* rng,char* result,I* stats){
 try{
    auto&t=x->a;Rng r(seed);if(rng && rng[0])r.set_state_hex(rng);
    const double k0=c[0],D=c[1],k4=c[2],eps=c[3];const I target=(I)c[4];
    auto action=[&](I dn,I da,I db){
        I a=t.n41+da,b=t.n32+db,z=a-target;
        return -(k0+6*D)*(double)(t.N0()+dn)+k4*(double)(a+b)+D*(double)a+eps*(double)(z*z);
    };
    auto delta=[&](I n,I a,I b){return action(n,a,b)-action(0,0,0);};
    for(I j=0;j<attempts;j++){
        Move m;int res=t.propose_fast(r,2,true,1.,delta,m);
        ++stats[3*(int)m+res];
    }
    auto h=r.state_hex();require(h.size()==64);
    std::memcpy(result,h.c_str(),65);return 1;
 }catch(...){return 0;}
}
