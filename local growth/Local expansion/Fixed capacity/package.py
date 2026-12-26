from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from datetime import datetime
root=Path(__file__).resolve().parent
base=root.parent.parent
files=[p for pattern in ('*.md','*.py','*.png','*/*.json','*/*.npz') for p in root.glob(pattern)]
files.extend([root.parent/'screen_20261226_140202_342544/wave.npz',base/'Adaptive diamond/requirements.txt'])
stamp=datetime.now().strftime('%Y%m%d_%H%M%S')
target=root/('capacity_'+stamp+'.zip')
with ZipFile(target,'x',compression=ZIP_DEFLATED) as z:
    for f in sorted(files):z.write(f,f.relative_to(base))
with ZipFile(target) as z:
    assert z.testzip() is None and all(z.read(f.relative_to(base).as_posix())==f.read_bytes() for f in files)
    p=root/('verify_'+stamp);p.mkdir();z.extractall(p)
print(target.name,len(files),target.stat().st_size)
