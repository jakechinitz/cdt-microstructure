from pathlib import Path
from datetime import datetime
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parent;home=root.parent
ret=home/'Irregular'/'Retained'
sources=[f for pat in ('*.py','*.md','*.png','*/*.json','screen_*/*.npz') for f in root.glob(pat)]
sources.extend(ret/p for p in ('retained.py','geometry.py','fit_20261226_122447_216285/coeff.json','Persistence/Records/Local/longer_20261226_134006_062298/coeff.json'))
sources.extend(home/'Irregular'/p for p in ('engine.py','static_test.py','lean.py','topology.py','budget.py','impulse.py'))
for sub,files in [('Local split','links front metric_front'),('Adaptive diamond','model local evolve'),('Native 3D','native metric aligned diagonal collocated fixtures waves'),('Native 3D/Readiness','crossing timing mirror'),('Native 3D/Moving web','frame testframe')]:
    sources.extend(home/sub/(f+'.py') for f in files.split())
sources.append(home/'Adaptive diamond'/'requirements.txt')
stamp=datetime.now().strftime('%Y%m%d_%H%M%S')
target=root/('expansion_'+stamp+'.zip')
with ZipFile(target,'x',compression=ZIP_DEFLATED) as z:
    for f in sorted(sources):z.write(f,f.relative_to(home))
with ZipFile(target) as z:
    assert z.testzip() is None
    assert all(z.read(f.relative_to(home).as_posix())==f.read_bytes() for f in sources)
    path=root/('verify_'+stamp);path.mkdir();z.extractall(path)
print(target.name,len(sources),target.stat().st_size)
