import sys,subprocess
from pathlib import Path
from datetime import datetime
where=Path(__file__).resolve().parent
file=where/('certificate_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')+'.txt')
with file.open('x') as out:
    for name in ('walls','birth','repeat_birth','volume'):
        print(name,flush=True)
        res=subprocess.run([sys.executable,'-B',name+'.py'],cwd=where,check=True,capture_output=True,text=True)
        print(name,res.stdout,sep='\n',file=out)
print(file)
