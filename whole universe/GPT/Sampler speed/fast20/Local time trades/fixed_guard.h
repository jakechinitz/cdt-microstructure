// Test shortest undirected closed walk of integer winding +1 or -1.
// Seed must have this period. This is an optional conditioned ensemble.
static int FIX,wl[4096],wn,gmode=0,gvertex=-1;
static long found_=0,ub=0,um=0,otherLong=0,otherShort=0;
typedef struct { int v,d,parent,next; long long z; } WNode;
static WNode *wq;
static int wcap;
static int walk_bound(int origin,int bound,int record){
 static int first[MV],used[MV],near[MV],tick,stamp;
 if(!wcap){wcap=4096;wq=malloc(wcap*sizeof *wq);if(!wq)exit(97);}
 if(tick==2000000000){memset(used,0,sizeof used);tick=0;}tick++;
 int tail=1;wq[0]=(WNode){origin,0,-1,-1,0};
 first[origin]=0;used[origin]=tick;
 for(int i=0;i<tail;i++){
  int u=wq[i].v,d=wq[i].d+1;
  if(d>(bound+1)/2)break;
  if(stamp==2000000000){memset(near,0,sizeof near);stamp=0;}stamp++;
  near[u]=stamp;
  for(int j=0;j<sn[u];j++)for(int b=0;b<5;b++){
   int v=C[st[u][j]][b];if(near[v]==stamp)continue;near[v]=stamp;
   long long z=wq[i].z+WW(u,v);
   int old=used[v]==tick?first[v]:-1,dup=0;
   for(int l=old;l>=0;l=wq[l].next){
    if(wq[l].z==z)dup=1;
    if(llabs(z-wq[l].z)==1&&wq[l].d+d<=bound){
     if(record){
      int p=d-1;for(int h=i;h>=0;h=wq[h].parent)wl[p--]=wq[h].v;
      wn=d;for(int h=l;h>=0;h=wq[h].parent)wl[wn++]=wq[h].v;
     }
     return 1;
    }
   }
   if(dup)continue;
   if(tail>=wcap){wcap*=2;wq=realloc(wq,sizeof(*wq)*wcap);if(!wq)exit(97);}
   used[v]=tick;first[v]=tail;wq[tail++]=(WNode){v,d,i,old,z};
  }
 }
 return 0;
}
static int wit_ok(void){
 if(wn!=FIX+1||wl[0]!=wl[wn-1])return 0;
 long long z=0;for(int i=1;i<wn;i++){if(!adj(wl[i-1],wl[i]))return 0;z+=WW(wl[i-1],wl[i]);}
 return llabs(z)==1;
}
static int has_loop(void){
 if(wit_ok())return 1;
 static int seen[MV],tick;
 if(tick==2000000000){memset(seen,0,sizeof seen);tick=0;}tick++;
 for(int i=0;i<N4;i++){
  int *p=C[alive[i]];
  for(int a=0;a<5;a++)if(seen[p[a]]!=tick)for(int b=0;b<5;b++){
   if(a==b||!WW(p[a],p[b]))continue;
   seen[p[a]]=tick;
   if(walk_bound(p[a],FIX,1)){found_++;return 1;}
   break;
  }
 }
 return 0;
}
static int guard(void){
 if(!FIX)return 1;
 int x=-1;
 if(gmode<0)x=gvertex; // all new edges of a tent contraction meet x
 if(!gmode){
  if(no==2&&nn_==4)x=nw[0][3]; // new edge between last two vertices
  else if(no>nn_&&!(no==4&&nn_==2))x=nw[0][0]; // possible restored edge
 }
 // Splits and subdivisions cannot shorten. All other new shortcuts contain x.
 if(x>=0&&walk_bound(x,FIX-1,0)){
  if(gmode)um++;else otherShort++;return 0;
 }
 if(!has_loop()){
  if(gmode)ub++;else otherLong++;return 0;
 }
 return 1;
}
