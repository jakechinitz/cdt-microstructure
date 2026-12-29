// x carries the retained ID. h=1 peels off the future, h=-1 the past.
// For h=1 the x cap is negative and the neutral pieces go to y.
static long long trialsC[2],candidateC[2],passC[2],okC[2],directC[2],roundC;
static int surgery_sweep, surgery_index, auditC;
static FILE *events;
static double lastRatio;
static int xorder,yorder,spokes[MV];
static int sideC(int c,int x,int h){
 int s=0;
 for(int j=0;j<5;j++){
   int u=C[c][j];if(u==x)continue;
   int l=h*raw(x,u);if(l){if(s&&s!=l)return 9;s=l;}
 }
 return s;
}
// Validate the common link in the split proposal. Every shared simplex
// of the two off-edge stars must be a face of one of the separator triangles.
static int intersectionC(void){ PROF(28);
 for(int i=0;i<no;i++)if(sgn[i]<0)for(int j=0;j<no;j++)if(sgn[j]>=0){
    int v[4],m=0;
    for(int k=0;k<5;k++)if(on[old_[i][k]]==3){
        for(int l=0;l<5;l++)if(old_[i][k]==old_[j][l])v[m++]=old_[i][k];
    }
    if(!m)continue;
    int ok=0;
    for(int k=0;k<nt&&!ok;k++){
        int f=0;
        for(int t=0;t<m;t++)for(int l=0;l<3;l++)f+=cut[k][l]==v[t];
        ok=f==m;
    }
    if(!ok)return 0;
 }
 return 1;
}
static int plan_splitC(int x,int y,int h){ PROF(24);
 if(!nv||!nonlayer(total)||sn[x]>=CAP)return 0;
 int a=0,b=0,m=0;
 for(int i=0;i<sn[x];i++){
   int c=st[x][i],s=sideC(c,x,h);
   if(s==9)return 0;
   fid[c]=i;sgn[i]=s;
   a+=s<0;b+=s>0;m+=!s;
 }
 if(!a||!b||!m)return 0;
 for(int i=0;i<sn[x];i++){
   int c=st[x][i],cap=sgn[i]<0;
   memcpy(old_[no++],C[c],20);
   for(int j=0;j<5;j++){
      int u=C[c][j];nw[nn_][j]=u==x&&!cap?y:u;
      if(u==x)continue;
      if(!remember(u,raw(x,u),cap?1:2))return 0;
      if(!cap)continue;
      int f[4],k=0;for(int r=0;r<5;r++)if(r!=j)f[k++]=C[c][r];
      H *g=fnd(key(f,4));if(!g||g->c!=2)return 0;
      if(sgn[fid[g->x^c]]<0)continue;
      if(sn[x]+nt>=CAP)return 0;
      k=0;for(int r=0;r<4;r++)if(f[r]!=x)cut[nt][k++]=f[r];
      for(int r=0;r<3;r++)if(raw(x,cut[nt][r])||raw(cut[nt][r],cut[nt][(r+1)%3]))return 0;
      nt++;
   }
   nn_++;
 }
 if(!sphere_()||!intersectionC())return 0;
 for(int i=0;i<nvs;i++){
    int v=vs[i];
    if(on[v]==3&&val[v])return 0;
    if(on[v]&1){setp(x,v,val[v]);pw[np-1]=WW(x,v);}
    if(on[v]&2){setp(y,v,on[v]==3?-h:val[v]);pw[np-1]=WW(x,v);}
 }
 setp(x,y,h);
 for(int i=0;i<nt;i++){
   int *q=nw[nn_++];q[0]=x;q[1]=y;memcpy(q+2,cut[i],12);
 }
 xorder=a+nt;yorder=b+m+nt;
 return 1;
}
static int plan_joinC(int x,int y,int h){ PROF(23);
 if(y<0||sn[x]>=CAP||sn[y]>=CAP||only(x,h)!=y)return 0;
 int a=0,b=0,m=0;
 // Collect separator vertices first, to know which signs must be undone.
 for(int i=0;i<sn[x];i++){
   int c=st[x][i];if(!has(c,y))continue;
   int k=0;
   for(int j=0;j<5;j++){
      int u=C[c][j];if(u==x||u==y)continue;
      if(raw(x,u)||raw(y,u)!=-h||WW(x,u)!=WW(x,y)+WW(y,u))return 0;
      cut[nt][k++]=u;
   }
   for(k=0;k<3;k++)if(raw(cut[nt][k],cut[nt][(k+1)%3]))return 0;
   nt++;
 }
 if(nt<4||sn[x]+sn[y]-nt>CAP)return 0;
 for(int pass=0;pass<=1;pass++){
   int v=pass?y:x,other=pass?x:y;
   for(int i=0;i<sn[v];i++){
     int c=st[v][i],both=has(c,other);
     if(pass&&both)continue;
     memcpy(old_[no++],C[c],20);if(both)continue;
     int l=0;
     for(int j=0;j<5;j++){
        int u=C[c][j];nw[nn_][j]=u==v?x:u;if(u==v)continue;
        int common=adj(other,u);
        int d0=common?0:raw(v,u);
        if(common&&(raw(x,u)||raw(y,u)!=-h))return 0;
        if(d0){if(l&&l!=h*d0)return 0;l=h*d0;}
        if(!remember(u,d0,pass?2:1))return 0;
     }
     if(pass){if(l<0)return 0;b+=l>0;m+=l==0;}
     else{if(l!=-1)return 0;a++;}
     nn_++;
   }
 }
 if(!a||!b||!m||!link_ok(x,y)||!sphere_())return 0;
 for(int i=0;i<nvs;i++){
    int v=vs[i];setp(x,v,val[v]);pw[np-1]=adj(x,v)?WW(x,v):WW(x,y)+WW(y,v);
 }
 xorder=a+b+m;yorder=0;
 return 1;
}
static int contactC(int x,int y,int h,int split,int force){ PROF(22);
 reset_();trialsC[split]++;
 if(!(split?plan_splitC(x,y,h):plan_joinC(x,y,h)))return 0;
 candidateC[split]++;
 int v0=N0,n0=N4,dx=sn[x],dy=xorder,delta=nn_-no,was=nonlayer(total);
 lastRatio=dW(split?1:-1,delta)*((double)dy/dx)*n0/(n0+delta);
 if(!force&&U()>=lastRatio)return 0;
 passC[split]++;
 gmode=split?1:-1;gvertex=x;
 int ok=doit(1.);gmode=0;
 if(!ok)return 0;
 assert(sn[x]==dy&&sn[y]==yorder&&N4==n0+delta&&N0==v0+(split?1:-1));
 if(split){assert(vfre[nv-1]==y);nv--;}else vfre[nv++]=y;
 okC[split]++;
 int now=nonlayer(total);
 if(was!=now)directC[split]++;
 if(events)fprintf(events,"%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.16g\n",
   surgery_sweep,surgery_index,split,x,y,h,n0,N4,dx,dy,N0,was,now,lastRatio);
 return 1;
}
static int attemptC(void){
 int x=C[alive[RI(N4)]][RI(5)],split=RI(2),h=RI(2)?1:-1;
 int y=split?(nv?vfre[nv-1]:-1):only(x,h);
 int ok=contactC(x,y,h,split,0);np=0;return ok;
}
