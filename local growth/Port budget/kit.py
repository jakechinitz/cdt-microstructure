from pathlib import Path
from datetime import datetime
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parent;home=root.parent
sources=[f for pat in ('*.py','*.md','*.png','*/*.json') for f in root.glob(pat)
         if f.parent.name not in ('traffic_20261226_114132_806737','dispatch_20261226_115158_317114','wire_20261226_115313_296722','wire_20261226_115326_402353','wire_20261226_115339_011899')]
for sub,files in [('Local split','links front details active'),('Adaptive diamond','model local evolve'),('Native 3D','native metric aligned diagonal collocated fixtures waves'),('Native 3D/Readiness','crossing timing mirror'),('Native 3D/Moving web','frame testframe')]:
    sources.extend(home/sub/(f+'.py') for f in files.split())
sources.extend([home/'Adaptive diamond'/'requirements.txt',home/'Local split'/'metric_20261226_113159_388056'/'results.json'])
stamp=datetime.now().strftime('%Y%m%d_%H%M%S')
target=root/('four_ports_'+stamp+'.zip')
with ZipFile(target,'x',compression=ZIP_DEFLATED) as z:
    for f in sorted(sources):z.write(f,f.relative_to(home))
with ZipFile(target) as z:
    assert z.testzip() is None
    assert all(z.read(f.relative_to(home).as_posix())==f.read_bytes() for f in sources)
    path=root/('verify_'+stamp);path.mkdir();z.extractall(path)
print(target.name,len(sources),target.stat().st_size)
