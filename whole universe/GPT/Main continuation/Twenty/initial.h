// Initialization only, never used inside the production Markov chain.
static void new_seed(int p){
 assert(BINS==20 && (p==7 || p==0));
 seed(BINS,p);
 double a=phaseR(binsT);
 if(p){assert(N4==3920 && a<1e-10);return;}
 // Bring the 400-piece minimal product up to 1024 with legal spatial
 // subdivisions on four consecutive levels. No assumed profile in sampling.
 assert(N4==400);
 total=countpart(NULL,N4,1);correcting=1;
 for(int j=0;j<104;j++){
   int level=8+j%4, ok=0;
   for(int tries=0;tries<50000 && !ok;tries++){
     int c=alive[RI(N4)];
     if(interval[c]!=level)continue;
     Patch x;
     if(!spatialBase(c,RI(5),vfre[nv-1],&x))continue;
     if(x.bins[0]!=level && x.bins[1]!=level)continue;
     if(x.bins[0]!=level-1 && x.bins[1]!=level-1)continue;
     if(replaceS(x,1)){
       nv--;binsT[level]+=3;binsT[level-1]+=3;ok=1;
     }
   }
   assert(ok);
 }
 checkLabels();
 assert(N4==1024 && N0+nv==MV);
 a=phaseR(binsT); assert(a>.50 && a<.65);
}
