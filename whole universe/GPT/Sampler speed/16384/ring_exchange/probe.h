static void addRing(int m,int x,int z,int b,int c,int*r,int label){
 int e[2]={x,z};assert(fnd(key(e,2))->c==2*m&&!adj(b,c));
 assert(no+2*m<=PATCH_MAX&&nn_==no);
 for(int i=0;i<m;i++)for(int k=0;k<2;k++){
    int v[5]={x,z,k?b:c,r[i],r[(i+1)%m]};
    int w[5]={b,c,k?x:z,r[i],r[(i+1)%m]};
    memcpy(old_[no++],v,20);memcpy(nw[nn_++],w,20);
 }
 setp(b,c,label);pw[np-1]=WW(b,x)+WW(x,c);
 assert(pw[np-1]==WW(b,z)+WW(z,c));
}
static int flipRing(int m,int x,int z,int b,int c,int*r,int label){
 reset_();addRing(m,x,z,b,c,r,label);
 int ok=doit(1.);reset_();return ok;
}
static int maxR(void){int a=0;for(int i=1;i<MV;i++)if(sn[i]>sn[a])a=i;return a;}
static void fullRing(void){
 int bins[BINS];phaseR(bins);
 counts fresh=countpart(NULL,N4,1);assert(!memcmp(&total,&fresh,sizeof(counts))&&!total.x[0]);
}
static void test_ring(void){
 int n=N4,n0=N0,top=maxR(),peak=sn[top];
 fullRing();counts orig=total;u64 pre[2],post[2];digest(pre);
 double vol,W;diffweight(orig,&vol,&W);
 FILE*f=fopen("rings.txt","r");assert(f);
 int j=0,m,x,z,b,c,r[256],ok=0,global=0;
 printf("i,m,x,z,b,c,old,label,peak,tag,full\n");
 while(fscanf(f,"%d%d%d%d%d",&m,&x,&z,&b,&c)==5){
   assert(m>=3&&m<256);
   for(int l=0;l<m;l++)assert(fscanf(f,"%d",&r[l])==1);
   int lab=raw(x,z),a=sn[x],d0=sn[z],h=sn[b],g=sn[c];
   for(int l=-1;l<=1;l++){
      if(!flipRing(m,x,z,b,c,r,l))continue;
      assert(n==N4&&n0==N0&&raw(b,c)==l&&!adj(x,z));
      assert(sn[x]==a-m&&sn[z]==d0-m&&sn[b]==h+m&&sn[c]==g+m);
      double v,w;diffweight(total,&v,&w);assert(fabs(v-vol)<1.e-7&&fabs(w-W)<1.e-7);
      int all=sn[top]!=peak||ok%17==0;
      if(all){fullRing();global++;}
      int ht=sn[maxR()],tag=sn[top];
      assert(flipRing(m,b,c,x,z,r,lab));
      assert(!memcmp(&orig,&total,sizeof(counts))&&n==N4&&n0==N0);
      assert(sn[x]==a&&sn[z]==d0&&sn[b]==h&&sn[c]==g);
      if(all){digest(post);assert(!memcmp(pre,post,16));}
      printf("%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",j,m,x,z,b,c,lab,l,ht,tag,all);ok++;
   }
   j++;
 }
 fclose(f);fullRing();digest(post);assert(!memcmp(pre,post,16));
 fprintf(stderr,"N4=%d N0=%d peak=%d tag=%d tried=%d legal=%d global=%d\n",n,n0,peak,top,3*j,ok,global);
}
