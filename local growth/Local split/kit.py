from pathlib import Path
from datetime import datetime
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parent
parent=root.parent
files=[p for glob in ['*.py','*.md','*.png','*/*.json'] for p in root.glob(glob)]
for sub,items in [('Adaptive diamond','model local evolve'),('Native 3D','native metric aligned diagonal collocated fixtures waves'),('Native 3D/Moving web','frame testframe'),('Native 3D/Readiness','crossing timing mirror')]:
    files.extend(parent/sub/(n+'.py') for n in items.split())
files.extend(parent/'Adaptive diamond'/n for n in ['requirements.txt','README.md','PLAN.md'])
stamp=datetime.now().strftime('%Y%m%d_%H%M%S')
target=root/('local_split_'+stamp+'.zip')
with ZipFile(target,'x',compression=ZIP_DEFLATED) as z:
    for p in files:z.write(p,p.relative_to(parent))
with ZipFile(target) as z:
    assert z.testzip() is None
    assert all(p.read_bytes()==z.read(p.relative_to(parent).as_posix()) for p in files)
    path=root/('verify_'+stamp)
    path.mkdir()
    z.extractall(path)
print(target.name,len(files),target.stat().st_size)
