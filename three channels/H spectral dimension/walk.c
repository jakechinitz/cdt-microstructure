#include <stdint.h>
#include <stddef.h>
#define API __declspec(dllexport)
typedef double v4 __attribute__((vector_size(32),aligned(1)));
static int pos(uint64_t key, int mask, const int *tab, const uint64_t *keys){
    uint64_t x=key*11400714819323198485ULL;
    int z=(int)(x>>32)&mask;
    while(tab[z] && keys[tab[z]-1]!=key) z=(z+1)&mask;
    return z;
}
// Consume complete JSON dictionary entries, each one key followed by five ids.
API int parse(const char *b,int size,int k,int nbr,int n,int mask,int *tab,uint64_t *keys,int *g){
    int j=0;
    while(j<size){
        uint64_t a[6];
        while(j<size && (b[j]<'0'||b[j]>'9'))j++;
        if(j==size)break;
        if(k>=n)return -1;
        for(int l=0;l<6;l++){
            while(j<size && (b[j]<'0'||b[j]>'9'))j++;
            if(j==size)return -2;
            uint64_t v=0;
            while(j<size && b[j]>='0' && b[j]<='9'){v=v*10+(b[j++]-'0');}
            a[l]=v;
        }
        int z=pos(a[0],mask,tab,keys);
        if(!nbr){
            if(tab[z])return -3;
            keys[k]=a[0];tab[z]=k+1;
        }else{
            int i=tab[z]-1;
            if(i<0||g[5*i]>=0)return -4;
            for(int u=0;u<5;u++){
                int e=tab[pos(a[u+1],mask,tab,keys)]-1;
                if(e<0||e==i)return -5;
                g[5*i+u]=e;
            }
        }
        k++;
    }
    return k;
}
// Breadth-first order for locality. Map probes along with the vertices.
API int order(int n,const int *g,int *q,int *ix,int *out){
    int len=1;q[0]=0;ix[0]=0;
    for(int i=0;i<len;i++){
        int u=q[i];
        for(int j=0;j<5;j++){
            int v=g[5*u+j];
            if(v<0||v>=n||v==u)return -1;
            int back=0;
            for(int k=0;k<5;k++)back+=g[v*5+k]==u;
            if(back!=1)return -2;
            if(ix[v]==-1){ix[v]=len;q[len++]=v;}
            out[5*i+j]=ix[v];
        }
    }
    return len;
}
API void moments(int n,const int *g,v4 *x,v4 *prev,int begin,int end,int direct,v4 *sums){
    for(int m=begin;m<=end;m++){
        v4 total={0,0,0,0};
        double factor=(direct||m==1)?0.2:0.4;
        for(int i=0;i<n;i++){
            const int *h=g+i*5;
            v4 y=((x[h[0]]+x[h[1]])+(x[h[2]]+x[h[3]])+x[h[4]])*factor;
            if(!direct && m>1)y-=prev[i];
            prev[i]=y;
            total+=y*y;
        }
        sums[m]=total/n;
        v4 *tmp=prev;prev=x;x=tmp;
    }
}
