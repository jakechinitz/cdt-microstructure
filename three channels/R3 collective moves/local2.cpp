#include "bridge2.cpp"
// All short certificates assume an initially audited simplicial CDT state.
static bool mixed(T&t,const int* v,int n){
 for(int j=1;j<n;j++)if(t.vtime[v[j]]!=t.vtime[v[0]])return true;
 return false;
}
static bool test(T&t,const T::Site&s,const Undo&u,const std::vector<int>&news,int mode,I*stats){
 if(!mode)return t.passes_filters(news,2,true);
 bool ok=t.strictness_ok(news,2);
 if(ok) {
    bool certified=false;
    switch(s.mt){
     case Move::M28:case Move::M46:case Move::M64:certified=true;break;
     case Move::M82:{
       std::vector<int> both;t.common(u.vs,4,both);certified=both.size()==2;break;}
     case Move::M24:certified=mixed(t,s.v,4)&&t.vtime[u.a]!=t.vtime[u.b];break;
     case Move::M42:certified=mixed(t,s.v,2)&&mixed(t,u.vs,4);break;
     case Move::M33:certified=mixed(t,s.v,3)&&mixed(t,u.vs,3);break;
    }
    if(!certified)ok=t.causal_slice_ok(news);
    else ++stats[32+(int)s.mt];
 }
 if(mode==2){
    bool ref=t.passes_filters(news,2,true);
    if(ref!=ok)throw std::logic_error("certificate disagrees with H");
 }
 return ok;
}
#include "early.h"
static int ordinary(T&t,Rng&r,const double*c,int mode,I*stats,std::vector<int>&news){
 T::Site s;t.choose_site(r,s);bool skip=mode&&!possible(t,s);if(skip&&mode==1)return 3*(int)s.mt;
 T::CountDelta d;Undo u;t.dry_=&d;
 bool legal=t.apply_site(s,news,u);t.dry_=nullptr;
 int base=3*(int)s.mt;
 if(skip&&legal)throw std::logic_error("early mismatch");if(!legal)return base;
 auto action=[&](I dn,I da,I db){
    I a=t.n41+da,b=t.n32+db,z=a-(I)c[4];
    return -(c[0]+6*c[1])*(double)(t.N0()+dn)+c[2]*(double)(a+b)+c[1]*(double)a+c[3]*(double)(z*z);
 };
 double ds=action(d.dN0,d.dN41,d.dN32)-action(0,0,0);
 double h=hastings_log(s.mt,t.N4(),t.N0());
 if(!(r.random()<std::exp(std::min(50.,-ds+h))))return base+1;
 require(t.apply_site(s,news,u));
 if(!test(t,s,u,news,mode,stats)){require(t.apply_undo(u));return base+1;}
 return base+2;
}
static int slab(T&t,int p){
 int a=t.vtime[t.pv[p][0]];
 for(int v:t.pv[p])if(t.vtime[v]==(a+t.K-1)%t.K)return t.vtime[v];
 return a;
}
static int face(T&t,Rng&r,T::Site&b,bool spatial){
 b.mt=spatial?Move::M28:Move::M24;b.n=4;b.pre_ok=true;
 int drop=-1;
 if(spatial){
  do{b.P=t.pent_bag.pick(r);}while(t.classify(t.pv[b.P].data())!=0);
  for(int i=0;i<5;i++){
   int j=0;for(int v:t.pv[b.P])j+=t.vtime[v]==t.vtime[t.pv[b.P][i]];
   if(j==1){drop=i;break;}
  }
 }else{
   b.P=t.pent_bag.pick(r);drop=(int)r.integers(5);
 }
 require(drop>=0);
 int k=0;for(int j=0;j<5;j++)if(j!=drop)b.v[k++]=t.pv[b.P][j];
 if(spatial)return t.vtime[b.v[0]];
 if(!mixed(t,b.v,4))return -1;
 int q=t.pn[b.P][drop],ap=-1;
 for(int v:t.pv[q])if(!t.contains(b.P,v))ap=v;
 require(ap>=0);
 if(t.vtime[ap]==t.vtime[t.pv[b.P][drop]])return -1;
 return slab(t,b.P);
}
static T::Site inverse(T&t,const Undo&u){
 T::Site s;s.mt=u.type;s.pre_ok=true;
 if(s.mt==Move::M28||s.mt==Move::M24){s.n=4;s.P=u.a;std::copy(u.vs,u.vs+4,s.v);}
 else {s.v[0]=u.a;s.v[1]=u.b;s.n=s.mt==Move::M82?1:2;}
 t.sort_by_key(s.v,s.n);
 return s;
}
static bool one(T&t,T::Site&s,Undo&u,std::vector<int>&news,int mode,I*stats){
 if(!t.apply_site(s,news,u))return false;
 if(test(t,s,u,news,mode,stats))return true;
 require(t.apply_undo(u));return false;
}
static void transfer(T&t,Rng&r,bool spatial,int mode,I*stats,std::vector<int>&news,bool back){
 int j=spatial?21:26;stats[j]++;
 T::Site a,b;a.pre_ok=true;
 int ta;
 if(spatial){
    a.mt=Move::M82;a.n=1;a.v[0]=t.vert_bag.pick(r);
    if(t.vinc[a.v[0]].size()!=8)return;
    ta=t.vtime[a.v[0]];
 }else{
    a.mt=Move::M42;a.P=t.pent_bag.pick(r);a.n=2;
    int idx[2];r.choice(5,2,idx);
    for(int k=0;k<2;k++)a.v[k]=t.pv[a.P][idx[k]];
    t.sort_by_key(a.v,2);if(!mixed(t,a.v,2))return;
    ta=slab(t,a.P);
    // Only temporal collapses with a mixed outer tetrahedron are allowed.
    T::CountDelta delta;t.dry_=&delta;Undo dummy;
    bool ok=t.apply_site(a,news,dummy);t.dry_=nullptr;
    if(!ok||delta.dN41!=0||delta.dN32!=-2)return;
 }
 stats[j+1]++;
 int tb=face(t,r,b,spatial);
 if(tb<0||std::abs(tb-ta)<3||t.K-std::abs(tb-ta)<3)return;
 stats[j+2]++;
 const I n=t.N0(),h=t.n41,k=t.n32;
 Undo ua,ub;
 if(!one(t,a,ua,news,mode,stats))return;
 require(spatial?!mixed(t,ua.vs,4):mixed(t,ua.vs,4));
 stats[j+3]++;
 if(!one(t,b,ub,news,mode,stats))require(t.apply_undo(ua));
 else{
    ++stats[j+4];
    if(back){
       auto c=inverse(t,ub),d=inverse(t,ua);Undo uc,ud;
       require(one(t,c,uc,news,mode,stats));
       require(one(t,d,ud,news,mode,stats));
    }
 }
 require(t.N0()==n&&t.n41==h&&t.n32==k);
}
// Fixed additions per ordinary sweep. Modes 0 reference, 1 short certificates, 2 shadow.
API int bench(State*x,I steps,I spatial,I temporal,const double*c,unsigned long long seed,
 const char*rng,char*result,I*stats,int mode,int back){
 try{
  T&t=x->a;Rng r(seed);if(rng&&*rng)r.set_state_hex(rng);
  std::vector<int> news;
  for(I j=0;j<steps;j++){int a=ordinary(t,r,c,mode,stats,news);stats[a]++;}
  for(I j=0;j<spatial;j++)transfer(t,r,true,mode,stats,news,back);
  for(I j=0;j<temporal;j++)transfer(t,r,false,mode,stats,news,back);
  auto h=r.state_hex();require(h.size()==64);std::memcpy(result,h.c_str(),65);return 1;
 }catch(...){return 0;}
}

