import history32 as h
from pathlib import Path
h.watch()
prefix='LOCAL_HISTORY_FINAL'
if Path(prefix+'.md').is_file():
    from history_chart import draw
    draw(prefix)
    with open(prefix+'.md','a',encoding='utf8') as f:
        f.write('\n![20k history](LOCAL_HISTORY_FINAL.png)\n')
