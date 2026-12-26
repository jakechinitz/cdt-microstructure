from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from datetime import datetime
root=Path(__file__).resolve().parent
base=root.parent.parent.parent
files=[f for pat in ('*.py','*.md','*.png','*/*.json') for f in root.glob(pat)]
files.extend(root.parent/f for f in ['counts.py','moving.py','tiles.py','larger_20261226_142242_902213/mixed7.json'])
files.extend([root.parent.parent/'screen_20261226_140202_342544/wave.npz',base/'Adaptive diamond/requirements.txt'])
stamp=datetime.now().strftime('%Y%m%d_%H%M%S')
target=root/('link_action_'+stamp+'.zip')
with ZipFile(target,'x',compression=ZIP_DEFLATED) as z:
    for f in sorted(files):z.write(f,f.relative_to(base))
with ZipFile(target) as z:
    assert z.testzip() is None and all(z.read(f.relative_to(base).as_posix())==f.read_bytes() for f in files)
    check=root/('verify_'+stamp);check.mkdir();z.extractall(check)
print(target.name,len(files),target.stat().st_size)
