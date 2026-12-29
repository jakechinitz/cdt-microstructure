typedef struct {int m,f[4],tips[2],bins[2],w;} Patch;
static int pure(Patch*p){
 for(int i=0;i<4;i++){
    for(int j=0;j<i;j++)if(raw(p->f[i],p->f[j]))return 0;
    for(int j=0;j<2;j++)if(raw(p->f[i],p->tips[j])!=2*j-1)return 0;
 }
 return p->bins[0]!=p->bins[1];
}
static int subdivided(int m,Patch*p){
 if(sn[m]!=8)return 0;
 p->m=m;p->tips[0]=p->tips[1]=-1;
 int l=0,each[2]={0};
 for(int i=0;i<8;i++){
    int c=st[m][i],h=-1;
    for(int j=0;j<5;j++){
       int v=C[c][j];if(v==m)continue;
       int s=raw(m,v);
       if(s){
          if(h>=0)return 0;h=s>0;
          if(p->tips[h]>=0&&(p->tips[h]!=v||interval[c]!=p->bins[h]))return 0;
          p->tips[h]=v;p->bins[h]=interval[c];each[h]++;
       }else{
          int k=0;while(k<l&&p->f[k]!=v)k++;
          if(k==l){if(l==4)return 0;p->f[l++]=v;}
       }
    }
    if(h<0)return 0;
 }
 if(each[0]!=4||each[1]!=4||l!=4||fnd(key(p->f,4)))return 0;
 srt(p->f,4);p->w=WW(m,p->f[0]);
 return pure(p);
}
static int spatialBase(int c,int k,int m,Patch*p){
 p->m=m;int l=0;
 for(int i=0;i<5;i++)if(i!=k)p->f[l++]=C[c][i];
 if(raw(p->f[0],p->f[1]))return 0;
 int v=C[c][k],s=raw(p->f[0],v);if(!s)return 0;
 int h=s>0;p->tips[h]=v;p->bins[h]=interval[c];
 int j=fnd(key(p->f,4))->x^c;p->bins[1-h]=interval[j];
 for(int r=0;r<5;r++)if(!has(c,C[j][r]))p->tips[1-h]=C[j][r];
 srt(p->f,4);p->w=0;
 return pure(p);
}
static int countSpatial(Patch a){
 int t=0,h=0;Patch p;
 for(int i=0;i<N4;i++)for(int k=0;k<5;k++)if(spatialBase(alive[i],k,a.m,&p)){
    h++;t+=!memcmp(a.f,p.f,16);
 }
 assert(t==2&&h%2==0);return h/2;
}
static int replaceS(Patch p,int up){
 int pair[2][5],big[8][5];
 for(int i=0;i<2;i++){
    pair[i][0]=p.tips[i];memcpy(pair[i]+1,p.f,16);
    for(int j=0;j<4;j++){
       int *q=big[i*4+j];q[0]=p.tips[i];q[1]=p.m;
       int t=2;for(int k=0;k<4;k++)if(j!=k)q[t++]=p.f[k];
    }
 }
 reset_();no=up?2:8;nn_=10-no;
 memcpy(old_,up?pair:big,20*no);memcpy(nw,up?big:pair,20*nn_);
 if(up){
    for(int i=0;i<6;i++){
       int u=i<4?p.f[i]:p.tips[i-4];setp(p.m,u,i<4?0:(i==4?-1:1));
       pw[np-1]=p.w+(i?WW(p.f[0],u):0);
    }
 }
 int ok=doit(1.);np=0;
 int n=ok?nn_:no;
 for(int i=0;i<n;i++)interval[alive[N4-n+i]]=p.bins[i/(n/2)];
 return ok;
}
static int transferS(int qa){
 int m=C[alive[RI(N4)]][RI(5)];Patch a,b;hits[0]++;
 if(!subdivided(m,&a))return 0;
 hits[1]++;u64 initial[2],par[2],check[2],end[2];int H=0;
 if(qa)digest(initial);
 if(!replaceS(a,0)){hits[2]++;return 0;}hits[3]++;
 if(qa){digest(par);H=countSpatial(a);}
 int ok=0;
 for(int i=0;i<48&&!ok;i++)ok=spatialBase(alive[RI(N4)],RI(5),m,&b);
 if(ok)hits[4]++;
 if(ok&&b.bins[0]!=a.bins[0]&&b.bins[0]!=a.bins[1]&&b.bins[1]!=a.bins[0]&&b.bins[1]!=a.bins[1]){
    hits[5]++;
    if(replaceS(b,1)){
       for(int i=0;i<2;i++){binsT[a.bins[i]]-=3;binsT[b.bins[i]]+=3;}
       hits[6]++;
       if(qa){
          checkLabels();digest(end);Patch rev;
          assert(subdivided(m,&rev)&&!memcmp(&rev,&b,sizeof(b)));assert(replaceS(rev,0));
          digest(check);assert(!memcmp(par,check,16));assert(countSpatial(b)==H);
          assert(replaceS(a,1));digest(check);assert(!memcmp(check,initial,16));
          assert(replaceS(a,0)&&replaceS(b,1));digest(check);assert(!memcmp(check,end,16));
          printf("S,%d,%d,%d,%d,%d,%d,%d,%d",N4,N0,H,m,a.bins[0],a.bins[1],b.bins[0],b.bins[1]);
          for(int i=0;i<4;i++)printf(",%d",b.f[i]);printf("\n");
       }
       return 1;
    }else hits[7]++;
 }
 assert(replaceS(a,1));if(qa){digest(check);assert(!memcmp(check,initial,16));}return 0;
}
