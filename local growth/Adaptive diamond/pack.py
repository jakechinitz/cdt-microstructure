"""Build a source and results archive. Use exclusive creation to preserve previous kits."""
from pathlib import Path
from datetime import datetime
import zipfile,sys
base=Path(__file__).resolve().parent
other=base.parent/'Native 3D'
sources=[*base.glob('*.py'),*base.glob('*.md'),*base.glob('*.txt'),*base.glob('*.png'),*base.glob('*/*.json')]
for sub,names in [('', 'native metric aligned diagonal collocated fixtures waves'),('Readiness','crossing timing mirror'),('Moving web','frame testframe')]:
    sources.extend(other/sub/(n+'.py') for n in names.split())
stamp=datetime.now().strftime('%Y%m%d_%H%M%S')
target=base/('diamond_'+stamp+'.zip')
with zipfile.ZipFile(target,'x',compression=zipfile.ZIP_DEFLATED) as z:
    for s in sorted(sources):z.write(s,s.relative_to(base.parent))
with zipfile.ZipFile(target) as z:
    assert z.testzip() is None
    assert all(z.read(p.relative_to(base.parent).as_posix())==p.read_bytes() for p in sources)
    if '--extract' in sys.argv:
        root=base/('checkkit_'+stamp)
        root.mkdir()
        z.extractall(root)
print(target.name,len(sources),target.stat().st_size)
