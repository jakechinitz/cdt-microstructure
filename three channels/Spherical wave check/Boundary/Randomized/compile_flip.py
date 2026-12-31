from random_start import *
import subprocess
if __name__=='__main__':
    zig=Path(os.environ['TEMP'])/'SolNativeCompiler_20261226/ziglang/zig.exe'
    dst=here0/'flip.dll';assert not dst.exists()
    obj=[old/'triangulation.obj',old/'checks.obj']
    cmd=[zig,'c++','-std=c++17','-O3','-DM_PI=3.14159265358979323846','-DNDEBUG','-IC:/cdt_phase_test/engine/src','-I',base,'-shared',here0/'flip.cpp',*obj,'-o',dst]
    r=subprocess.run(cmd,cwd=here0,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,creationflags=subprocess.IDLE_PRIORITY_CLASS|subprocess.CREATE_NO_WINDOW)
    print(r.stdout.decode()[:1500])
    assert not r.returncode
    put(here0/'engine.json',{p.name:sha(p) for p in [here0/'flip.cpp',dst,here0/'MOVES.md']})
