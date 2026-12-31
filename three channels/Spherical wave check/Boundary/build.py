"""Build an isolated variant, guarding only edits to the marked slice."""
from pathlib import Path
import ctypes,os,subprocess,json,hashlib
base=Path(__file__).resolve().parent
old=base.parents[2]/'Boundary growth 2026-12-25/R5 200k/Exchange'
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
def build():
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
    verified=json.loads((old/'exchange2.dll.json').read_bytes())
    assert all(sha(p)==h for p,h in verified.items())
    src=Path('C:/cdt_phase_test/engine/src')
    h=(src/'triangulation.hpp').read_text()
    text=(old/'bridge2.cpp').read_text()
    start=h.index('    Site st;',h.index('int propose_fast'))
    code=h[start:h.index('\n  }',start)]
    code=code.replace('    Move mt;', '    Move mt;').replace('    mt = st.mt;', '''    mt = st.mt;
    // Before any surgery. Boundary rejects are self loops, never redraw.
    if(pin>=0 && st.pre_ok && (mt==Move::M28||mt==Move::M82||mt==Move::M46||mt==Move::M64)
          && vtime[st.v[0]]==pin){ ++veto;return 0; }''')
    for key in ['choose_site','vtime','dry_','apply_site','N4','N0','markers_on','refresh_vertex','passes_filters','apply_undo']:
        code=code.replace(key,'t.'+key)
    code=code.replace('Site st;', 'T::Site st;').replace('CountDelta d;', 'T::CountDelta d;').replace('action_delta(', 'delta(')
    code=code.replace('d.dt.N','d.dN')
    assert '++veto' in code and 'delta(d.dN0, d.dN41, d.dN32)' in code
    text=text.replace('API int step(State*x,','API int constrained(State*x,int pin,')
    text=text.replace('    for(I j=0;j<attempts;j++){','''    std::vector<int32_t> scratch_;
    const double beta=1.;const int strictness=2;const bool causal=true;
    I& veto=stats[21];
    auto attempt=[&](T& t,Rng& rng,Move& mt){
'''+code+'''
    };
    for(I j=0;j<attempts;j++){''')
    text=text.replace('t.propose_fast(r,2,true,1.,delta,m)','attempt(t,r,m)')
    dst=base/'boundary2.cpp'
    if dst.exists():assert dst.read_text()==text
    else:
        with dst.open('x') as f:f.write(text)
    zig=Path(os.environ['TEMP'])/'SolNativeCompiler_20261226/ziglang/zig.exe'
    dll=base/'boundary.dll'
    assert not dll.exists()
    cmd=[zig,'c++','-std=c++17','-O3','-DM_PI=3.14159265358979323846','-DNDEBUG','-I',src,'-shared',dst,old/'triangulation.obj',old/'checks.obj','-o',dll]
    subprocess.run(cmd,check=True,cwd=base,creationflags=subprocess.IDLE_PRIORITY_CLASS|subprocess.CREATE_NO_WINDOW)
    with (base/'build.json').open('x') as f:
        json.dump({**verified,**{str(p):sha(p) for p in [old/'triangulation.obj',old/'checks.obj',dst,dll]}},f,indent=2)
if __name__=='__main__':build()
