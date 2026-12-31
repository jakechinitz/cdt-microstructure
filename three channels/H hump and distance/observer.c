#include <stdint.h>
#define API __declspec(dllexport)
// allowed arcs first, blocked neighbours filled with -1
API int balls(int n,const int *g,int z,const int *starts,int steps,int *visited,int *queue,int *result) {
    for(int i=0;i<n;i++)visited[i]=-1;
    for(int s=0;s<z;s++) {
        const int origin=starts[s];
        int *h=result+(steps+1)*s;
        int head=0,end=1;
        queue[0]=origin;visited[origin]=s;h[0]=1;
        for(int d=1;d<=steps;d++){
            int prev=end;
            for(;head<prev;head++) {
                const int *a=g+5*queue[head];
                for(int j=0;j<5;j++){
                    int u=a[j];
                    if(u<0)break;
                    if(visited[u]!=s){
                        visited[u]=s;
                        queue[end++]=u;
                    }
                }
            }
            if(end>n)return -1;
            h[d]=end;
        }
    }
    return 0;
}
API int nearpeak(int n,const int *g,const int *slab,const int *seed,int *dist,int *q) {
    int end=0;
    for(int i=0;i<n;i++){
        dist[i]=seed[i]?0:-1;
        if(seed[i])q[end++]=i;
    }
    for(int j=0;j<end;j++){
        int u=q[j];
        for(int a=0;a<5;a++){
            int v=g[u*5+a];
            if(slab[u]==slab[v] && dist[v]<0){
                dist[v]=1+dist[u];q[end++]=v;
            }
        }
    }
    return n-end;
}
// For each directed step the lower and upper vertices are disjoint.
// No lateral transmissions. The marker array is reused between origins.
API int arrows(int K,const int *off,const int *v,const int *nb,int z,const int *src,const int *slab,int steps,int *hit,int *any,int *all){
    for(int j=0;j<z;j++){
        const int r=src[j], s=j+1;
        for(int u=nb[r];u<5;u++)hit[v[r*5+u]]=s;
        int a=1,b=1;
        any[j*(steps+1)]=all[j*(steps+1)]=1;
        for(int d=1;d<=steps;d++){
            int t=(slab[j]+d)%K;
            for(int i=off[t];i<off[t+1];i++){
                const int *p=v+i*5;
                int count=0,m=nb[i];
                for(int u=0;u<m;u++)count+=hit[p[u]]==s;
                if(!count)continue;
                a++;b+=count==m;
                for(int u=m;u<5;u++)hit[p[u]]=s;
            }
            any[j*(steps+1)+d]=a;
            all[j*(steps+1)+d]=b;
        }
    }
    return 0;
}
