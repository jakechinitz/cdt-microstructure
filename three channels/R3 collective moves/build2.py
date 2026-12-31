from pathlib import Path
import os,sys,hashlib,json,subprocess,psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
here=Path(__file__).resolve().parent
e=here.parents[1]/'Boundary growth 2026-12-25/R5 200k/Exchange'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
for name,h in json.loads((e/'exchange2.dll.json').read_bytes()).items():assert sha(name)==h
dest=here/(sys.argv[1]+'.dll')
assert not dest.exists()
zig=Path(os.environ['TEMP'])/'SolNativeCompiler_20261226/ziglang/zig.exe'
args=['c++','-std=c++17','-O3','-DM_PI=3.14159265358979323846','-DNDEBUG','-I','C:/cdt_phase_test/engine/src','-I',str(e),'-shared','local2.cpp',str(e/'triangulation.obj'),str(e/'checks.obj'),'-o',dest.name]
subprocess.run([zig,*args],cwd=here,check=True,creationflags=subprocess.CREATE_NO_WINDOW)
with (here/(dest.name+'.json')).open('x') as f:json.dump({str(k):sha(k) for k in [here/'early.h',here/'PLAN.md',here/'local2.cpp',dest,e/'exchange2.dll.json',e/'triangulation.obj',e/'checks.obj']},f,indent=2)

