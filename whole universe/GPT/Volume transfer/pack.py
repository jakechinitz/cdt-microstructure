from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
d=Path.cwd();root=d.parents[1]
files={p for p in d.iterdir() if p.is_file() and p.suffix in '.py .md .csv .geom .wind .txt .c .h .dat .png .log'.split()}
for folder,items in {
    'Replica exchange':'angle.dat length.h start.h batch.h ladder.c exchange.h RESULTS.md',
    'Contact bridge':'scan_kernel.h correct.h bridge.h audit.h degree.py',
    'Simplex without slices':'causal.py',
    'Local time trades':'fixed_guard.h checked_meas.h',
    'Capacity incidence':'test_rule.py incidence.py'}.items():
    for f in items.split():files.add(d.parent/folder/f)
for n in ['thin','spread','contactA','contactB']:
    for ext in ['txt','wind']:files.add(d.parent/'Replica exchange'/(n+'_on_3000.'+ext))
for p in files:assert p.is_file(),p
out='Volume_transfer.zip'
with ZipFile(out,'x',compression=ZIP_DEFLATED,compresslevel=5) as z:
    for p in sorted(files):z.write(p,p.relative_to(root).as_posix())
with ZipFile(out) as z:assert z.testzip() is None and len(z.namelist())==len(files)
print(len(files),Path(out).stat().st_size)
