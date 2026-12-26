from pathlib import Path
from datetime import datetime
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parent;home=root.parent.parent
sources=[f for pat in ('*.py','*.md','*.png','*/*.json','gravity_*/*.npz') for f in root.glob(pat)]
sources=[p for p in sources if not p.parent.name.startswith(('pilot_','short_','packet_20261226_1229'))]
sources.extend(home/'Irregular'/p for p in ('engine.py','static_test.py','lean.py','topology.py','budget.py','impulse.py','gravity_20261226_120159_986117/metric.json'))
for sub,files in [('Local split','links front metric_front'),('Adaptive diamond','model local evolve'),('Native 3D','native metric aligned diagonal collocated fixtures waves'),('Native 3D/Readiness','crossing timing mirror'),('Native 3D/Moving web','frame testframe')]:
    sources.extend(home/sub/(f+'.py') for f in files.split())
sources.append(home/'Adaptive diamond'/'requirements.txt')
stamp=datetime.now().strftime('%Y%m%d_%H%M%S')
target=root/('retained_'+stamp+'.zip')
with ZipFile(target,'x',compression=ZIP_DEFLATED) as z:
    for f in sorted(sources):z.write(f,f.relative_to(home))
with ZipFile(target) as z:
    assert z.testzip() is None
    assert all(z.read(f.relative_to(home).as_posix())==f.read_bytes() for f in sources)
    path=root/('verify_'+stamp);path.mkdir();z.extractall(path)
print(target.name,len(sources),target.stat().st_size)
