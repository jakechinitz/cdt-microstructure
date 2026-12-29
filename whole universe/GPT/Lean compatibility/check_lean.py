"""Check the bridge with pinned upstream declarations, using the local mathlib cache."""
from pathlib import Path
import sys,os,subprocess,json
os.environ['LEAN_NUM_THREADS']='1'
sys.path.insert(0,str(Path('../../Unified closure 2026-10-21').resolve()))
from lean_environment import pinned_environment
lean,lake,env,version=pinned_environment()
repo=Path(sys.argv[1]);commit='63bccaab8ffd0341c4aa43c4e1cd8d2bdca12138'
def src(p):
    return subprocess.check_output(['git','-C',str(repo),'show',commit+':'+p]).decode('utf8')
assert src('lean-toolchain').strip()=='leanprover/lean4:v4.35.0'
assert '4.35.0' in version
def pin(s):return next(p['rev'] for p in json.loads(s)['packages'] if p['name']=='mathlib')
assert pin(src('lake-manifest.json'))==pin(Path('../../Unified closure 2026-10-21/formalization/lake-manifest.json').read_text())
q=src('Entropic/AppQ/Algebra.lean').splitlines()
h=src('Entropic/Extensions20261119/HostCount.lean')
own=Path('NativeCompatibility.lean').read_text(encoding='utf8').splitlines()
# No use of cached Entropic objects. Re-elaborate the relevant upstream declarations.
combined='\n'.join(['import Mathlib.Tactic','import Mathlib.Analysis.SpecialFunctions.Log.Basic',
    'import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic','noncomputable section',
    'namespace Entropic.AppQ','open Real',*q[287:305],*q[391:414],'end Entropic.AppQ','end',
    h.split('\n',1)[1],'end',*own[2:]])
p=Path('CheckedSource.lean')
if not p.exists():p.write_text(combined,encoding='utf8')
assert p.read_text(encoding='utf8')==combined
print(commit,version,pin(src('lake-manifest.json')),flush=True)
proc=subprocess.run([str(lean),str(p)],env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
print(proc.stdout.decode('utf8',errors='replace'))
sys.exit(proc.returncode)
