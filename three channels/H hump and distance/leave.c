#include <stdint.h>
#define API __declspec(dllexport)
typedef uint64_t U;
// One bit per origin. The two buffers are current and next frontiers.
API int many(int n,int deg,const int *g,int k,const int *sites,const int *src,
    int *q,int *r,U *seen,U *a,U *b,const unsigned char *dest,int *hist,int cap){
    int l=64,remain=64*(k-1);
    for(int j=0;j<64;j++){
        int u=sites[src[j]];
        if(u<0 || u>=n || seen[u])return -1;
        q[j]=u;seen[u]=a[u]=((U)1)<<j;
    }
    for(int d=1;d<cap && l;d++){
        int t=0;
        for(int j=0;j<l;j++){
            int u=q[j];U mask=a[u];a[u]=0;
            for(int z=0;z<deg;z++){
                int v=g[u*deg+z];U x=mask&~seen[v];
                if(x){
                    if(!b[v]) r[t++]=v;
                    b[v]|=x;
                    seen[v]|=x;
                }
            }
        }
        int lo=0,hi=0;
        for(int j=0;j<t;j++){
            int v=r[j];
            if(dest[v]){
                lo+=__builtin_popcount((uint32_t)b[v]);
                hi+=__builtin_popcount((uint32_t)(b[v]>>32));
            }
        }
        hist[d]=lo;hist[cap+d]=hi;
        remain-=lo+hi;
        if(!remain)return d;
        int *p=q;q=r;r=p;U *s=a;a=b;b=s;l=t;
    }
    return -2;
}
// Single-source traversal, also used to check per-depth counts independently.
API int one(int n,int deg,const int *g,int k,const int *sites,const int *src,
    int *q,int *dist,int *hist,int cap){
    for(int i=0;i<64;i++){
        for(int j=0;j<n;j++)dist[j]=-1;
        int end=1;q[0]=sites[src[i]];dist[q[0]]=0;
        for(int j=0;j<end;j++){
            int u=q[j];
            for(int t=0;t<deg;t++){
                int v=g[deg*u+t];
                if(dist[v]<0){dist[v]=dist[u]+1;q[end++]=v;}
            }
        }
        if(end!=n)return -1;
        for(int j=0;j<k;j++){
            int d=dist[sites[j]];
            if(d>=cap)return -2;
            if(d)hist[(i>=32?cap:0)+d]++;
        }
    }
    return 0;
}
