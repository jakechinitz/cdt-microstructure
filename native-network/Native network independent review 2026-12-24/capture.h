/* Included between report() and main() by instrument.py.
   Only observe the current state. Never call the generator or the loop routines. */
static FILE *frame_file;
static void snapshot(long w) {
    if (!frame_file) return;
    fprintf(frame_file,"{\"w\":%ld,\"L\":%d,\"T\":%d,\"rng\":[%llu,%llu],\"time3\":%d,\"cycles\":[",
      w,L,T,(unsigned long long)x[0],(unsigned long long)x[1],D3);
    for(int t=0;t<T;t++) fprintf(frame_file,"%s%d",t?",":"",H[t]);
    fprintf(frame_file,"],\"ports\":[");
    for(int t=0;t<T;t++) {
        fprintf(frame_file,"%s[",t?",":"");
        for(int a=0;a<n;a++)for(int p=0;p<4;p++){
            int b=nb[t][a][p],g=gg[t][a][p],q=P[g][p];
            if(va[t][b][q]!=a||pa[t][b][q]!=p){fprintf(stderr,"inconsistent reciprocal port\n");exit(3);}
            fprintf(frame_file,"%s%d",a||p?",":"",12*b+g);
        }
        fprintf(frame_file,"]");
    }
    fprintf(frame_file,"]}\n");
    if(fflush(frame_file) || ferror(frame_file)){fprintf(stderr,"snapshot failed\n");exit(3);}
}
static void observed_report(long w,double rate){
    report(w,rate);
    snapshot(w);
}
static void open_capture(int argc,char **argv) {
    if(argc<9 || atoi(argv[1])<2 || atoi(argv[1])>8 || atoi(argv[2])<2 ||
       atoi(argv[2])>TM || atol(argv[6])<8 || atol(argv[7])<0) {
        fprintf(stderr,"Expected L=2..8 T=2..32 space time variant sweeps>=8 prep>=0 seed [prepBits]\n");
        exit(2);
    }
    const char *name=getenv("NET3_FRAMES");
    if(!name || !*name) return;
    FILE *existing=fopen(name,"rb");
    if(existing){fclose(existing); fprintf(stderr,"refusing to overwrite frames\n");exit(2);}
    frame_file=fopen(name,"wbx");
    if(!frame_file){perror("create frames");exit(2);}
}
