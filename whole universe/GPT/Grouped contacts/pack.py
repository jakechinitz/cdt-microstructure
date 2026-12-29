from run import *
from zipfile import ZipFile,ZIP_DEFLATED
d=Path.cwd();anchor=d.parents[1]
files={p for p in d.iterdir() if p.is_file() and p.suffix in '.c .py .md .dat .png .csv .bin .geom .wind .events .times .lengths .txt .h .batch'.split() and not p.name.startswith(('initial','audit0','disabled.','disabled_'))}
for folder,items in {
    'Free shortest loop':'angle.dat length.h start.h loop.c loop.py review.py scores.csv frames.csv summary.csv RESULTS.md',
    'Contact bridge':'scan_kernel.h correct.h bridge.h audit.h degree.py recover.py launch.py RESULTS.md',
    'Paired faces':'read.py test.py RESULTS.md',
    'Capacity incidence':'incidence.py test_rule.py FINDING.md CHANNELS_AND_CLOCK.md',
    'Counting control':'evaluate.py',
    'Fragmentation':'segment.py',
    'Block size screen':'scores.py analyze.py',
    'Simplex without slices':'causal.py',
    'Local time trades':'fixed_guard.h checked_meas.h',
    'Concentration':'read_seed.h',
    'Fixed time geometry':'analysis_fixed.py validate.py clock_section.py launch_fixed.py',
    'Corrected universe screen':'stats.py launch.py',
    'Independent universe tests':'GATES.md'}.items():
    for name in items.split():files.add(d.parent/folder/name)
for stem in starts:
    for ext in ['.txt','.wind']:files.add((src/(stem+ext)).resolve())
for n in names:
    for ext in ['.bin','.times','.geom','.lengths','.events','.csv']:files.add((base/(n+ext)).resolve())
files.add(anchor/'Free webs 2026-12-26/Whole universe/One or many/seg.py')
for f in files:assert f.is_file(),f
zname='Grouped_contacts.zip'
with ZipFile(zname,'x',compression=ZIP_DEFLATED,compresslevel=4) as z:
    for p in sorted(files):z.write(p,p.relative_to(anchor).as_posix())
with ZipFile(zname) as z:assert z.testzip() is None and len(z.namelist())==len(files)
print(len(files),Path(zname).stat().st_size)
