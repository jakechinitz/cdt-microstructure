from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import csv
d=Path.cwd()
anchor=d.parents[1]
files={p for p in d.iterdir() if p.is_file() and p.suffix in ('.py','.c','.h','.md','.dat','.times','.csv','.wind','.txt','.geom','.png')}
for folder,names in {
    'Block size screen':'scan.c scan_kernel.h correct.h angle.dat full_check.py scan_run.py runs.py scores.py analyze.py lengths.py',
    'Simplex without slices':'causal.py types4.py',
    'Local time trades':'fixed_guard.h checked_meas.h',
    'Concentration':'read_seed.h',
    'Fixed time geometry':'analysis_fixed.py validate.py clock_section.py launch_fixed.py',
    'Corrected universe screen':'stats.py launch.py',
    'Independent universe tests':'GATES.md'}.items():
    for name in names.split():files.add(d.parent/folder/name)
cl=anchor/'Free webs 2026-12-26/Whole universe/One or many'
files.update([cl/'seg.py',cl/'RULE.txt'])
for row in csv.DictReader(open('saved.csv')):
    folder={'Claude':cl,'screen':d.parent/'Block size screen','rotation':d.parent/'Concentration'}[row['group']]
    files.add(folder/(row['web']+'.txt'))
    if folder!=cl:files.add(folder/(row['web']+'.wind'))
for f in files:assert f.is_file(),f
zname='Fragmentation.zip'
with ZipFile(zname,'x',compression=ZIP_DEFLATED,compresslevel=6) as z:
    for p in sorted(files):z.write(p,p.relative_to(anchor).as_posix())
with ZipFile(zname) as z:assert z.testzip() is None and len(z.namelist())==len(files)
print(len(files),Path(zname).stat().st_size)
