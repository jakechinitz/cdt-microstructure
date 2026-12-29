from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from driver import names,starts,src,group
d=Path.cwd();anchor=d.parents[1]
files={p for p in d.iterdir() if p.is_file() and p.suffix in '.c .py .md .dat .png .csv .bin .geom .wind .events .times .lengths .txt .h .local .swaps .frames'.split()}
for folder,items in {
    'Free shortest loop':'angle.dat start.h length.h loop.py independent.py',
    'Grouped contacts':'group.c batch.h bins.csv RESULTS.md',
    'Contact bridge':'scan_kernel.h correct.h bridge.h audit.h degree.py',
    'Paired faces':'read.py test.py',
    'Capacity incidence':'incidence.py test_rule.py',
    'Counting control':'evaluate.py',
    'Fragmentation':'segment.py',
    'Block size screen':'scores.py analyze.py',
    'Simplex without slices':'causal.py',
    'Local time trades':'fixed_guard.h checked_meas.h',
    'Fixed time geometry':'analysis_fixed.py validate.py clock_section.py launch_fixed.py',
    'Corrected universe screen':'stats.py launch.py'}.items():
    for name in items.split():files.add(d.parent/folder/name)
for stem in starts:
    for ext in ['.txt','.wind']:files.add((src/(stem+ext)).resolve())
for n in names:
    files.add((group/(n+'.times')).resolve())
for ext in ['.bin','.geom','.lengths']:files.add((group/(names[0]+ext)).resolve())
files.add(anchor/'Free webs 2026-12-26/Whole universe/One or many/seg.py')
for f in files:assert f.is_file(),f
zname='Replica_exchange.zip'
with ZipFile(zname,'x',compression=ZIP_DEFLATED,compresslevel=4) as z:
    for p in sorted(files):z.write(p,p.relative_to(anchor).as_posix())
with ZipFile(zname) as z:assert z.testzip() is None and len(z.namelist())==len(files)
print(len(files),Path(zname).stat().st_size)
