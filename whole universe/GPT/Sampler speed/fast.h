// No saved pointer into T. The lookup table can relocate entries on erase.
static inline int local_has(int c,int x){
 const int *v=C[c];
 return (v[0]==x)|(v[1]==x)|(v[2]==x)|(v[3]==x)|(v[4]==x);
}
static int star(const int*f,int k,int*o,int mx){
 int j=0;
 for(int i=1;i<k;i++)if(sn[f[i]]<sn[f[j]])j=i;
 int b=f[j],n=0,rest[5],s=0;
 for(int i=0;i<k;i++)if(i!=j)rest[s++]=f[i];
 for(int i=0;i<sn[b];i++){
   int c=st[b][i];int ok=!s||local_has(c,rest[0]);
   if(ok&&s>=2)ok=local_has(c,rest[1]);
   if(ok&&s>=3)ok=local_has(c,rest[2]);
   if(ok&&s>=4)ok=local_has(c,rest[3]);
   if(ok){if(n>=mx)return mx+1;o[n++]=c;}
 }
 return n;
}
// One cached pair of bitsets per live simplex. Zero means invalid.
// Given the sign test, the time edges are a complete bipartite graph.
static inline unsigned parts(int c){
 unsigned old=groups[c];if(old)return old;
 const int *p=C[c];unsigned lo=0,hi=0;
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
    int z=raw(p[i],p[j]);
    if(z>0){lo|=1u<<i;hi|=1u<<j;}
    if(z<0){lo|=1u<<j;hi|=1u<<i;}
 }
 assert(lo && hi && !(lo&hi));
 return groups[c]=lo|(hi<<5);
}
static inline int where_in(const int*p,int x){
 return p[0]==x?0:p[1]==x?1:p[2]==x?2:p[3]==x?3:4;
}
static inline int side_cached(int c,int x){
 unsigned b=parts(c);unsigned bit=1u<<where_in(C[c],x);
 return !!(b&bit)-!!((b>>5)&bit);
}
// Deduplicate local faces by their complete vertex keys. A collision never
// means equality. A saturated direct slot merely repeats the original check.
typedef struct {u64 id;unsigned gen;} MemoKey;
static inline int seen_here(MemoKey *tab,unsigned gen,u64 q){
 MemoKey *e=tab+((q*0x9e3779b97f4a7c15ULL)>>51);
 if(e->gen==gen&&e->id==q)return 1;
 e->gen=gen;e->id=q;return 0;
}
