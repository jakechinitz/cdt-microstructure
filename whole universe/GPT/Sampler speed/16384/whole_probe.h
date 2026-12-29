// Diagnostic only. Never linked into production.
static void patch_probe(void){
 static int neighbours[MV];
 int x=0;
 for(int i=1;i<MV;i++)if(sn[i]>sn[x])x=i;
 int n=sn[x],points=N0,volume=N4;
 assert(n>1024 && n<PATCH_MAX && nv);
 counts original=total;
 u64 before0[2],after[2];
 digest(before0);
 int bins[BINS];phaseR(bins);
 assert(cone(&x,1));
 // Copy an entire real star. First force rejection after deletion and
 // re-insertion to exercise winding and label rollback, then commit identity.
 for(int test=1;test>=0;test--){
    reset_();
    for(int i=0;i<n;i++){
       int c=st[x][i];
       memcpy(old_[no++],C[c],20);
       memcpy(nw[nn_++],C[c],20);
    }
    for(int v=0;v<MV;v++)if(v!=x&&adj(x,v)){
       setp(x,v,raw(x,v));pw[np-1]=WW(x,v);
    }
    inject_failure=test;
    probed_weight=0;
    assert(doit(1.)==!test);
    assert(probed_weight==1);
    reset_();digest(after);
    counts verify=countpart(NULL,N4,1);
    assert(!memcmp(before0,after,16)&&N0==points&&N4==volume);
    assert(!memcmp(&verify,&original,sizeof(counts))&&!memcmp(&total,&original,sizeof(counts)));
    phaseR(bins);
 }
 fprintf(stderr,"peak=%d volume=%d commit and forced rollback match\n",n,N4);
 if(BINS==20){
    // A conventional split on the strictly layered fixture would introduce
    // forbidden (1,1) pieces. The paired rule must veto it even when large.
    assert(n>2048);reset_();
    long long pre=vetoes;
    lastCut=0;
    assert(!split_(x,vfre[nv-1],1,1));
    fprintf(stderr,"split old=%d new=%d separator=%d paired vetoes=%lld\n",no,nn_,lastCut,vetoes-pre);
    assert(no==n&&nn_>n&&lastCut==nn_-no);
    reset_();digest(after);assert(!memcmp(before0,after,16));
    assert(!memcmp(&total,&original,sizeof(counts)));
 }
 // Test the full time-arrow code on the maximum-order vertex. A legal
 // update must also succeed in reverse and return the exact web.
 int tries=0,rev=0,spokes=0;
 for(int i=0;i<n;i++){
    int c=st[x][i];
    for(int j=0;j<5;j++){
       int u=C[c][j];if(u==x||neighbours[u])continue;
       neighbours[u]=1;spokes++;
       if(rev>=4)continue;
       for(int h=-1;h<=1;h+=2){
          reset_();tries++;
          if(!block(x,u,h,c))continue;
          reset_();digest(after);assert(memcmp(before0,after,16));
          counts fresh=countpart(NULL,N4,1);assert(!memcmp(&total,&fresh,sizeof(counts)));
          assert(block(x,u,h,c));reset_();digest(after);
          assert(!memcmp(before0,after,16)&&!memcmp(&total,&original,sizeof(counts)));
          rev++;
       }
    }
 }
 reset_();phaseR(bins);
 fprintf(stderr,"spokes=%d block attempts=%d accepted roundtrips=%d\n",spokes,tries,rev);
 assert(N0==points&&N4==volume&&sn[x]==n);
}
