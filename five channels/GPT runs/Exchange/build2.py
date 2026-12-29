"""Build from the local H sources, preserving old builds."""
import os,sys,subprocess as sp,hashlib,json,ctypes
from pathlib import Path
here=Path(__file__).resolve().parent
src=Path('C:/cdt_phase_test/engine/src')
zig=Path(os.environ['TEMP'])/'SolNativeCompiler_20261226/ziglang/zig.exe'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def build(*args):
    print(args,flush=True)
    sp.run([zig,'c++','-std=c++17','-O3','-DM_PI=3.14159265358979323846','-DNDEBUG','-I',str(src),*args],check=True,cwd=here,creationflags=sp.BELOW_NORMAL_PRIORITY_CLASS|sp.CREATE_NO_WINDOW,stdout=sp.PIPE,stderr=sp.STDOUT)
if __name__=='__main__':
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
    if sys.argv[1]=='base':
        for name in ('triangulation','checks'):
            if not (here/(name+'.obj')).exists():build('-c',src/(name+'.cpp'),'-o',name+'.obj')
    else:
        dll=here/(sys.argv[1]+'.dll')
        assert not dll.exists()
        build('-shared','bridge2.cpp','triangulation.obj','checks.obj','-o',dll.name)
        with (here/(dll.name+'.json')).open('x') as f:
            json.dump({str(p):sha(p) for p in [src/m for m in ('triangulation.cpp','triangulation.hpp','checks.cpp','checks.hpp','rng.hpp')]+[here/'bridge2.cpp',dll]},f,indent=2)
