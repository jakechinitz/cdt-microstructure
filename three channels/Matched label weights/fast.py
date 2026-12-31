from graphs import *
import ctypes as ct,subprocess
def generate():
    lines=['__declspec(dllexport) void tally(int n, int (*a)[4],int *t, long long *out){']
    for num,g in enumerate(patterns()):
        aut=list(nx.isomorphism.GraphMatcher(g,g).isomorphisms_iter())
        vs=list(g)
        # prefer fast small cycles
        order=max((o for root in vs for o in [greedy(g,root)]),key=lambda o:[sum(g.has_edge(u,v) for v in o[:k]) for k,u in enumerate(o)])
        lines+=['for(int x0=0;x0<n;x0++){']
        orbits=[]
        for j,v in enumerate(order):
            orbits.append({a[v] for a in aut})
            aut=[a for a in aut if a[v]==v]
            if not j:continue
            prev=[i for i,u in enumerate(order[:j]) if g.has_edge(v,u)]
            test=['x%d%sx%d'%(j,'<=' if v in orbits[i] else '==',i) for i in range(j)]
            if len(prev)>1:
                test+=['('+'&&'.join(f'a[x{i}][{l}]!=x{j}' for l in range(4))+')' for i in prev[1:]]
            lines.append(f'for(int i{j}=0;i{j}<4;i{j}++){{int x{j}=a[x{prev[0]}][i{j}]; if('+'||'.join(test)+')continue;')
        lines+=['out[t[x0]*%d+%d]++;'%(len(patterns_cache),num),'}'*len(g)]
    return '\n'.join(lines+['}'])
def greedy(g,r):
    o=[r]
    while len(o)<len(g):
        o.append(max(set(g)-set(o),key=lambda x:(sum(g.has_edge(x,y) for y in o),sum(sum(g.has_edge(y,z) for z in o) for y in g[x] if y not in o),g.degree(x),-x)))
    return o
patterns_cache=patterns()
def compilelib():
    src=generate()
    with open('tally.c','x') as f:f.write(src)
    zig=Path(os.environ['LOCALAPPDATA'])/'CodexNet3Tools/ziglang/zig.exe'
    subprocess.run([zig,'cc','-O3','-shared','-o','tally.dll','tally.c'],check=True)
def calc(A,L,n):
    A=np.ascontiguousarray(A,dtype=np.int32);L=np.ascontiguousarray(L,dtype=np.int32)
    y=np.zeros((n,len(patterns_cache)),np.int64)
    dll.tally(ct.c_int(len(A)),*[ct.c_void_p(x.ctypes.data) for x in (A,L,y)])
    return y
def run(names):
    global dll
    dll=ct.CDLL(str(here/'tally.dll'))
    start=time.time()
    ref={r['t']:r for r in map(json.loads,open('32_1.jsonl'))}
    for name in names:
        with open('fast'+name+'.jsonl','x') as out:
            for t,web in frames(name):
                tet,L,meta=extract(*web)
                A=dual(tet)
                counts=calc(A,L,len(meta))
                row=dict(web=name,t=t,meta=meta.tolist(),counts=counts.tolist())
                if name=='32_1' and t in ref:assert ref[t]==row
                print(json.dumps(row),file=out,flush=True)
                print(name,t,round(time.time()-start,2),flush=True)
if __name__=='__main__':
    if not (here/'tally.dll').exists():compilelib()
    run(sys.argv[1:])
