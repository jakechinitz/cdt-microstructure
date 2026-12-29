// Random oriented incidence -> collapse -> parent link tree cut -> re-expand.
// This proposal is only used at alpha=1, with the paired-face rule.
#define LIM 256
typedef struct {int n,v,k,bin,u[LIM][4],tet[LIM][4],flag[LIM],seam[14][3];} LinkR;
static long rs[10];
static int slots[MC];
static int bothB(int v){
 int b=0;for(int i=0;i<sn[v];i++)b|=1<<interval[st[v][i]];return b;
}
static int linkR(int v,LinkR *L,int tail){
 int n=sn[v];if(n>LIM||n<5)return 0;
 L->v=v;L->n=n;L->bin=bothB(v);
 if(__builtin_popcount(L->bin)!=2)return 0;
 for(int i=0;i<n;i++)slots[st[v][i]]=i;
 for(int i=0;i<n;i++){
    int c=st[v][i],j=0;
    L->flag[i]=apos[c]>=N4-tail;
    for(int a=0;a<5;a++)if(C[c][a]!=v)L->tet[i][j++]=C[c][a];
    for(int a=0;a<4;a++){
       int f[4]={v},z=1;
       for(int b=0;b<4;b++)if(a!=b)f[z++]=L->tet[i][b];
       H*h=fnd(key(f,4));assert(h&&h->c==2);
       L->u[i][a]=slots[h->x^c];
    }
 }
 return 1;
}
static void treeR(LinkR *L){
 int n=L->n,w[LIM],done[LIM]={1},queue[LIM],head[LIM],next[LIM];
 for(int i=0;i<n;i++){head[i]=-1;L->flag[i]=0;}
 for(int i=1;i<n;i++){
    int v=i;
    while(!done[v]){w[v]=L->u[v][RI(4)];v=w[v];}
    v=i;
    while(!done[v]){done[v]=1;int u=w[v];next[v]=head[u];head[u]=v;v=u;}
 }
 queue[0]=1+RI(n-1);int end=1;
 for(int i=0;i<end;i++){
    int a=queue[i];L->flag[a]=1;
    for(int j=head[a];j!=-1;j=next[j])queue[end++]=j;
 }
}
// Check a connected closed triangulated surface with one circular link at
// every vertex and Euler characteristic two. k is even and at most 14.
static int sphereR(LinkR*L){
 int k=L->k,u[10],n=0,ids[14][3],ed[10][10]={0},seen=1;
 for(int i=0;i<k;i++)for(int j=0;j<3;j++){
   int x=L->seam[i][j],z=0;while(z<n&&u[z]!=x)z++;
   if(z==n){if(n>=k/2+2)return 0;u[n++]=x;}ids[i][j]=z;
 }
 if(n!=k/2+2)return 0;
 for(int i=0;i<k;i++)for(int j=0;j<3;j++){
    int a=ids[i][j],b=ids[i][(j+1)%3];ed[a][b]++;ed[b][a]++;
 }
 for(int a=0;a<n;a++){
    int m=0;
    for(int b=0;b<n;b++)if(ed[a][b]){
       if(ed[a][b]!=2)return 0;m|=1<<b;
    }
    int h=m&-m,old;
    do{old=h;
       for(int i=0;i<k;i++)for(int j=0;j<3;j++)if(ids[i][j]==a){
          int pair=(1<<ids[i][(j+1)%3])|(1<<ids[i][(j+2)%3]);if(pair&h)h|=pair;
       }
    }while(h!=old);
    if(h!=m)return 0;
 }
 for(int t=0;t<n;t++)for(int a=0;a<n;a++)if(seen>>a&1)
    for(int b=0;b<n;b++)if(ed[a][b])seen|=1<<b;
 return seen==(1<<n)-1;
}
static int screenR(LinkR*L,int k){
 int n=L->n,h=0,t=0,f=0;
 for(int i=0;i<n;i++)if(L->flag[i]){
   for(int j=0;j<4;j++)if(!L->flag[L->u[i][j]]){
      if(h==k)return 0;
      int a=0;
      for(int b=0;b<4;b++)if(b!=j)L->seam[h][a++]=L->tet[i][b];
      h++;
   }
 }
 if(h!=k)return 0;L->k=k;
 int blue[10],nb=0,dg[10]={0};
 for(int i=0;i<h;i++){
   int *q=L->seam[i],colored=0,idx[3],nz=0;
   for(int j=0;j<3;j++){
      int g=raw(L->v,q[j]);
      if(g){colored=1;t|=g>0;f|=g<0;}
      else{
         int z=0;while(z<nb&&blue[z]!=q[j])z++;
         if(z==nb){if(nb==10)return 0;blue[nb++]=q[j];}idx[nz++]=z;
      }
   }
   if(!colored&&!raw(q[0],q[1])&&!raw(q[0],q[2])&&!raw(q[1],q[2]))return 0;
   for(int a=0;a<nz;a++)for(int b=a+1;b<nz;b++)if(!raw(blue[idx[a]],blue[idx[b]])){
      dg[idx[a]]++;dg[idx[b]]++;
   }
 }
 if(!t||!f||nb<3)return 0;
 for(int i=0;i<nb;i++)if(dg[i]!=4)return 0;
 return sphereR(L);
}
// Dense grounded Laplacian cofactor. Skip zeros when eliminating.
static double tauR(LinkR*L,int side){
 static double a[LIM][LIM];int idx[LIM],n=0;
 for(int i=0;i<L->n;i++)idx[i]=(side<0||L->flag[i]==side)?n++:-1;
 assert(n>0);n--;
 for(int i=0;i<L->n;i++){
    int j=idx[i];if(j<0||j>=n)continue;
    memset(a[j],0,n*sizeof(double));
    for(int b=0;b<4;b++){int m=idx[L->u[i][b]];if(m>=0){a[j][j]++;if(m<n)a[j][m]--;}}
 }
 double z=0;
 for(int i=0;i<n;i++){
    double d=a[i][i];assert(d>0.);z+=log(d);
    for(int j=i+1;j<n;j++)if(a[j][i]){
       double l=a[j][i]/d;for(int k=i+1;k<n;k++)a[j][k]-=l*a[i][k];
    }
 }
 return z;
}
static double oddsR(LinkR*L){return tauR(L,0)+tauR(L,1)-tauR(L,-1)+log((double)L->k/(L->n-1));}
static int linkOK(int x,int y,int k){
 int e[2]={x,y},ks[14];if(star(e,2,ks,k)!=k)return 0;
 if(sn[x]+sn[y]-2*k>LIM||sn[x]<=k||sn[y]<=k)return 0;
 int b=bothB(x);if(__builtin_popcount(b)!=2||b!=bothB(y))return 0;
 int w=WW(x,y);
 for(int i=0;i<sn[y];i++){
    int c=st[y][i],p[4],n=0;
    if(has(c,x))continue;
    for(int j=0;j<5;j++){
       int v=C[c][j];if(v==y||!adj(x,v))continue;
       if(raw(x,v)!=raw(y,v)||WW(x,v)!=w+WW(y,v))return 0;
       p[n++]=v;
    }
    for(int m=1;m<(1<<n);m++){
       int q[5]={x},h=1;
       for(int j=0;j<n;j++)if(m>>j&1)q[h++]=p[j];
       if(h==5){int slot;if(star(q,h,&slot,1))return 0;continue;}
       if(!fnd(key(q,h)))continue;
       int found=0;for(int j=0;j<k&&!found;j++){
          int ok=1;for(int a=1;a<h;a++)ok&=has(ks[j],q[a]);found=ok;
       }
       if(!found)return 0;
    }
 }
 for(int i=0;i<k;i++)for(int j=0;j<5;j++){
    int v=C[ks[i]][j];if(v!=x&&v!=y&&(raw(x,v)!=raw(y,v)||WW(x,v)!=w+WW(y,v)))return 0;
 }
 return 1;
}
// Preserve every internal edge, including edges temporarily lost in the patch.
static int applyR(int x,int y,int up,int lift){
 int oldbins[LIM+14],newbins[LIM+14];
 for(int i=0;i<no;i++){int c;assert(star(old_[i],5,&c,1)==1);oldbins[i]=interval[c];}
 if(!up){
    int b=0;for(int i=0;i<no;i++){int j=0;while(j<5&&old_[i][j]!=x)j++;if(j==5)newbins[b++]=oldbins[i];}
    assert(b==nn_);
 }else{
    for(int i=0;i<no;i++)newbins[i]=oldbins[i];
    for(int i=no;i<nn_;i++){
       int f[4]={x,nw[i][2],nw[i][3],nw[i][4]},c[2];assert(star(f,4,c,2)==2);
       assert(interval[c[0]]==interval[c[1]]);newbins[i]=interval[c[0]];
    }
 }
 static int marked[MV],rev;rev++;int dest=up?y:x,src=up?x:y;
 for(int i=0;i<nn_;i++)for(int j=0;j<5;j++){
    int u=nw[i][j];if(u==dest||marked[u]==rev)continue;marked[u]=rev;
    if(u==src){setp(dest,u,0);pw[np-1]=-lift;}
    else{setp(dest,u,raw(src,u));pw[np-1]=WW(src,u)+(up?-lift:lift);}
 }
 // Non-spoke edges can temporarily disappear. Restore them from current records.
 static int em[MV],idx[MV],stamp;static unsigned char seen[4*LIM+4][4*LIM+4];
 int n=0;stamp++;
 for(int i=0;i<nn_;i++)for(int j=0;j<5;j++){
    int u=nw[i][j];if(u==dest)continue;
    if(em[u]!=stamp){em[u]=stamp;idx[u]=n++;memset(seen[idx[u]],0,4*LIM+4);}
    for(int b=0;b<j;b++){
       int v=nw[i][b];if(v==dest||seen[idx[u]][idx[v]])continue;
       seen[idx[u]][idx[v]]=seen[idx[v]][idx[u]]=1;
       setp(u,v,raw(u,v));pw[np-1]=WW(u,v);
    }
 }
 for(int i=0;i<nn_;i++){int g[5];if(!signs(nw[i],g)){np=0;return 0;}}
 int ok=doit(1.);np=0;
 int nend=ok?nn_:no;
 for(int i=0;i<nend;i++)interval[alive[N4-nend+i]]=ok?newbins[i]:oldbins[i];
 return ok;
}
static int shrinkR(int x,int y){
 int lift=WW(x,y);
 reset_();
 for(int i=0;i<sn[y];i++){
    int c=st[y][i];memcpy(old_[no++],C[c],20);
    if(!has(c,x)){for(int j=0;j<5;j++){int u=C[c][j];nw[nn_][j]=u==y?x:u;}nn_++;}
 }
 return applyR(x,y,0,lift);
}
static int growR(LinkR*L,int y,int lift){
 int x=L->v;reset_();
 for(int i=0;i<L->n;i++)if(L->flag[i]){
    memcpy(old_[no],L->tet[i],16);old_[no++][4]=x;
    memcpy(nw[nn_],L->tet[i],16);nw[nn_++][4]=y;
 }
 for(int i=0;i<L->k;i++){nw[nn_][0]=x;nw[nn_][1]=y;memcpy(nw[nn_++]+2,L->seam[i],12);}
 return applyR(x,y,1,lift);
}
static int relocate(int qa){
 int c=alive[RI(N4)],i=RI(5),j=RI(4);if(j>=i)j++;
 int x=C[c][i],y=C[c][j],e[2]={x,y};rs[0]++;
 H*h=fnd(key(e,2));int k=h->c;
 if(h->l||k<10||k>14||(k&1))return 0;
 rs[1]++;if(!linkOK(x,y,k))return 0;rs[2]++;
 LinkR a,b,z;u64 hx[2],hp[2],hy[2],hz[2];int w=WW(x,y);
 if(qa)digest(hx);
 if(!shrinkR(x,y))return 0;rs[3]++;
 assert(linkR(x,&a,nn_)&&screenR(&a,k));
 if(qa)digest(hp);
 int vsR[6000],n=0;
 for(int l=0;l<MV;l++)if(sn[l])vsR[n++]=l;
 assert(n==N0);
 for(int r=0;r<64;r++){
    int v=vsR[RI(n)];if(!linkR(v,&b,0))continue;
    treeR(&b);if(!screenR(&b,k))continue;
    rs[4]++;if(a.bin&b.bin)break;rs[5]++;
    double la=oddsR(&a),lb=oddsR(&b);
    if(log(U())>=la-lb)break;rs[6]++;
    if(!growR(&b,y,0))break;
    assert(linkOK(v,y,k));
    for(int l=0;l<k;l++)binsT[interval[alive[N4-k+l]]]++;
    for(int l=0;l<k;l++){
       int f[4]={x,a.seam[l][0],a.seam[l][1],a.seam[l][2]},cs[2];assert(star(f,4,cs,2)==2);
       binsT[interval[cs[0]]]--;
    }
    if(qa){
       checkLabels();digest(hy);
       assert(shrinkR(v,y));digest(hz);assert(!memcmp(hz,hp,16));
       assert(linkR(v,&z,nn_)&&screenR(&z,k)&&fabs(oddsR(&z)-lb)<1.e-8);
       assert(growR(&a,y,w));digest(hz);assert(!memcmp(hz,hx,16));
       assert(shrinkR(x,y)&&growR(&b,y,0));digest(hz);assert(!memcmp(hz,hy,16));
       printf("Q,%d,%d,%d,%d,%.14g,%.14g",x,y,v,k,la,lb);
       for(int l=0;l<b.n;l++)if(b.flag[l])for(int u=0;u<4;u++)printf(",%d",b.tet[l][u]);
       puts("");
    }
    rs[7]++;return 1;
 }
 assert(growR(&a,y,w));if(qa){digest(hz);assert(!memcmp(hx,hz,16));}return 0;
}
