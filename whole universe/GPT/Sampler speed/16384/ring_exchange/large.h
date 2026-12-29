static int shellR[2000][4],sepR[2000][3];
static int splitR(int x,int y,int k,int f,int up){
 reset_();assert(!up||!sn[y]);assert(k+f<PATCH_MAX);
 for(int i=0;i<k;i++){
   int a[5]={x},b[5]={y};memcpy(a+1,shellR[i],16);memcpy(b+1,shellR[i],16);
   memcpy(old_[no++],up?a:b,20);memcpy(nw[nn_++],up?b:a,20);
 }
 for(int i=0;i<f;i++){
    int a[5]={x,y};memcpy(a+2,sepR[i],12);
    memcpy(up?nw[nn_++]:old_[no++],a,20);
 }
 static int seenR[MV];memset(seenR,0,sizeof(seenR));
 for(int i=0;i<k;i++)for(int j=0;j<4;j++){
    int u=shellR[i][j];if(seenR[u])continue;seenR[u]=1;
    int from=up?x:y,to=up?y:x;int lab=raw(from,u);assert(lab!=9);
    setp(to,u,lab);pw[np-1]=WW(from,u);
 }
 if(up)setp(x,y,0);
 int ok=doit(1.);reset_();return ok;
}
static int peakR(void){int a=0;for(int i=0;i<MV;i++)if(sn[i]>a)a=sn[i];return a;}
static void globalR(void){
 phaseR(binsT);counts b=countpart(NULL,N4,1);
 assert(!memcmp(&b,&total,sizeof(b))&&!total.x[0]);
 for(int i=0;i<N4;i+=64){
    int k=0;for(int j=i;j<i+64&&j<N4;j++)memcpy(old_[k++],C[alive[j]],20);
    assert(touched(old_,k));
 }
 reset_();
}
static void test_ring(void){
 globalR();
 int n=N4,n0=N0,top=peakR(),x,k,f;
 counts orig=total;u64 pre[2],post[2];digest(pre);
 double vol,W;diffweight(orig,&vol,&W);
 FILE*fil=fopen("cases.txt","r");assert(fil);
 printf("index,x,before,f,k,donor,compensation,outcome,tag,other,peak,deltaW\n");
 int id=0;
 while(fscanf(fil,"%d%d%d",&x,&f,&k)==3){
    assert(k<2000&&f<2000&&sn[x]==top&&f%2==0&&f>=6);
    for(int i=0;i<k;i++)for(int j=0;j<4;j++)assert(fscanf(fil,"%d",&shellR[i][j])==1);
    for(int i=0;i<f;i++)for(int j=0;j<3;j++)assert(fscanf(fil,"%d",&sepR[i][j])==1);
    // Fixed donor selection for this feasibility test. Outside x's star.
    Patch p;int y;
    for(y=0;y<MV;y++)if(y!=x&&!adj(y,x)&&subdivided(y,&p)&&replaceS(p,0))break;
    assert(y<MV);
    Flip savedR[1000];int h=0;
    // Disjoint from the tagged vertex, preserve each removed time edge's winding.
    for(int a=0;a<N4&&2*h+6<f;a++){
       int z=alive[a];if(has(z,x))continue;
       int doneR=0;
       for(int u=0;u<5&&!doneR;u++)for(int v=u+1;v<5;v++){
          int i=C[z][u],j=C[z][v];Flip q;if(!findBig(i,j,&q))continue;
          int ok=1;for(int b=0;b<4;b++)if(q.f[b]==x)ok=0;
          if(!ok||WW(q.x,q.y)!=WW(q.x,q.f[0])+WW(q.f[0],q.y))continue;
          if(flip(q,0)){savedR[h++]=q;doneR=1;break;}
       }
    }
    assert(h*2+6==f);
    int ok=splitR(x,y,k,f,1);
    double v,w;diffweight(total,&v,&w);
    printf("%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.12g\n",id++,x,top,f,k,y,h,ok,sn[x],sn[y],peakR(),w-W);fflush(stdout);
    if(ok){
       assert(n==N4&&n0==N0&&sn[x]==top-k+f&&sn[y]==k+f);
       assert(fabs(w-W)<1.e-7&&fabs(v-vol)<1.e-7);
       globalR();
       assert(splitR(x,y,k,f,0));
    }
    while(h>0){h--;assert(flip(savedR[h],1));}
    assert(replaceS(p,1));reset_();phaseR(binsT);digest(post);
    assert(n==N4&&n0==N0&&peakR()==top&&!memcmp(pre,post,16)&&!memcmp(&total,&orig,sizeof(counts)));
 }
 fclose(fil);globalR();fprintf(stderr,"checked %d proposals\n",id);
}
