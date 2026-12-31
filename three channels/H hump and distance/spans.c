__declspec(dllexport) int walks(int n,int m,const int *g,const int *src,int *queue,int *dist,long long *hist) {
    for(int r=0;r<m;r++) {
        for(int i=0;i<n;i++) dist[i]=-1;
        int s=src[r];
        if(s<0||s>=n)return -1;
        int end=1;
        queue[0]=s;dist[s]=0;
        for(int j=0;j<end;j++) {
            int u=queue[j],d=dist[u]+1;
            for(int k=0;k<4;k++){
                int v=g[4*u+k];
                if(v<0||v>=n||v==u)return -2;
                if(dist[v]<0){
                    dist[v]=d;
                    queue[end++]=v;
                    hist[d+(r>=m/2?n:0)]++;
                }
            }
        }
        if(end!=n)return -3;
    }
    return 0;
}
