// Exact vertex link. Within each incident four-simplex, the four opposite
// vertices split into neutral and at most one non-neutral colour. Use one
// bit per vertex within each colour, falling back on the reference for >64.
static int link_vertex(int center){
 typedef struct {unsigned epoch;int index;} Name;
 static Name tag[MV];static unsigned epoch;
 if(++epoch==0){memset(tag,0,sizeof tag);epoch=1;}
 int count[3]={0},E[3]={0},F[3]={0};
 u64 links[3][64],cross[3][64];
 for(int i=0;i<sn[center];i++){
    int c=st[center][i], *p=C[c];
    unsigned b=parts(c),v=1u<<where_in(p,center);
    unsigned mask=(b&v)?(b>>5):((b>>5)&v)?b&31:0;
    int side=(b&v)?2:0;
    u64 bits[3]={0};
    for(unsigned left=31^v;left;left&=left-1){
       int j=__builtin_ctz(left),x=p[j],which=(mask>>j&1)?side:1;
       if(tag[x].epoch!=epoch){
          int z=count[which]++;
          if(z==64)return -1;
          tag[x]=(Name){epoch,z};links[which][z]=cross[which][z]=0;
       }
       bits[which]|=1ULL<<tag[x].index;
    }
    // The cliques define connectivity. An oriented mixed pair has one
    // non-neutral endpoint, so a set of neutral neighbours counts it once.
    u64 a=bits[1],t=bits[side];
    for(u64 q=a;q;q&=q-1)links[1][__builtin_ctzll(q)]|=a;
    for(u64 q=t;q;q&=q-1){
       int z=__builtin_ctzll(q);links[side][z]|=t;cross[side][z]|=a;
    }
    if(a&&t){F[side]++;E[side]+=3+(__builtin_popcount(mask)==2);}
 }
 for(int j=0;j<3;j++){
    if(!count[j])return 0;
    u64 visited=1,front=1;
    while(front){
      int a=__builtin_ctzll(front);front&=front-1;
      front|=links[j][a]&~visited;visited|=links[j][a];
    }
    if(__builtin_popcountll(visited)!=count[j])return 0;
    if(j!=1){
       int V=0;for(int h=0;h<count[j];h++)V+=__builtin_popcountll(cross[j][h]);
       if(V-E[j]/2+F[j]!=2)return 0;
    }
 }
 return 1;
}
static int cone(const int*f,int k){
 if(k!=1||np||!sn[f[0]])return cone_original(f,k);
 int z=link_vertex(f[0]);
 if(z<0)return cone_original(f,k);
#ifdef VERIFY_LOCAL
 assert(z==cone_original(f,k));
#endif
 return z;
}
