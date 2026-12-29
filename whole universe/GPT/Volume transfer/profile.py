from star import *
def buildP(zig):
    c=Path('benchS.h').read_text().replace('    report_measure(r+1);','''    report_measure(r+1);
    int profiles[10]={0};
    for(int i=0;i<N4;i++){
       int c=alive[i],g[5],q=0;assert(signs(C[c],g));
       for(int j=0;j<5;j++)q+=g[j]<0;
       if(q==1)profiles[interval[c]]++;
    }
    printf("P,%d",r);for(int j=0;j<10;j++)printf(",%d",profiles[j]);printf("\\\\n");''')
    put('profile.h',c)
    put('moveP.h',Path('moveS.h').read_text().replace('benchS.h','profile.h'))
    put('profile.c',Path('star.c').read_text().replace('moveS.h','moveP.h'))
    subprocess.run([zig,'cc','-O3','-march=native','profile.c','-o','profile.exe'],check=True)
def jobs(tag,mode,count,reps,seed):
    import inspect
    d={};exec(inspect.getsource(launch).replace('./star.exe','./profile.exe'),globals(),d)
    with ThreadPoolExecutor(2) as ex:list(ex.map(d['launch'],[(i,tag,mode,count,reps,seed) for i in range(4)]))
if __name__=='__main__':
    if 'build' in sys.argv:buildP(sys.argv[1])
    if 'short' in sys.argv:
        jobs('shortP',1,32,46000,285130)
        jobs('shortBase',0,32,10,284150)
    if 'long' in sys.argv:jobs('longP',1,32,460000,285140)
