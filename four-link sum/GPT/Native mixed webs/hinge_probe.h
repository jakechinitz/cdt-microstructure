/* Include after out, in, N in f.c. Diagnostic only. No RNG, no mutations.
   x denotes the outgoing side. The opposite side of each arrow is incoming.
   i,j are distinct ports of x, k the remaining choice of third family.
   Result 0 open path, 1 closed simple hexagon, 2 mismatch, 3 degenerate.
   Sum closed over i<j, k different, and all x. Divide by 3 for hexagons. */
static int h9_turn(int x,int i,int k,int j){
    int b=out[x][i],a=out[x][j];
    if(b<0 || a<0)return 0;
    int c=in[b][k],e=in[a][k];
    if(c<0 || e<0)return 0;
    int d=out[c][j],t=out[e][i];
    if(d<0 || t<0)return 0;
    if(d!=t)return 2;
    if(x==c || x==e || c==e || a==b || a==d || b==d)return 3;
    return 1;
}
/* Call on a consistent graph. Uses the full stars of vertices at distance 2.
   The third vertex on each path may be at distance 3. */
static void h9_count(long long *result){
    for(int i=0;i<4;i++)result[i]=0;
    for(int x=0;x<N;x++)for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)
        for(int k=0;k<4;k++)if(k!=i && k!=j)result[h9_turn(x,i,k,j)]++;
}
/* Local structural integrity only. 0 invalid, 1 valid as port bookkeeping.
   A return value of 1 gives no certificate of a four-dimensional filling. */
static int h9_ports_ok(int x){
    if(x<0 || x>=N)return 0;
    for(int f=0;f<4;f++){
        int a=out[x][f],b=in[x][f];
        if(a>=N || b>=N || a==x || b==x)return 0;
        if(a>=0 && in[a][f]!=x)return 0;
        if(b>=0 && out[b][f]!=x)return 0;
    }
    return 1;
}
