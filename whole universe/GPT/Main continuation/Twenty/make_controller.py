from pathlib import Path
s=Path('../manage.py').read_text()
s=s[:s.index('def prep()')]+s[s.index('def lane(n):'):s.index('def main():')]
def rep(a,b):
 global s
 assert a in s,a
 s=s.replace(a,b)
rep('from build import src,root,install','from prepare_install import install')
rep("offset={'even2048':0,'hump2048':100000,'even4096':0,'hump4096':100000}","offset={'even4096':0,'hump4096':0}")
rep('720304','720344')
rep("'<10i'","'<20i'")
rep("len(r)==15","len(r)==25")
rep("i*math.pi/5","i*math.pi/10")
rep("('-' if n=='even4096' else 'seeds/'+n+'.state')","'seeds/'+n+'.state'")
rep("if Path('PAUSE').exists():","if paused():")
rep("'main.exe'","'twenty.exe'")
rep("'=10','571221'","'=7','812121'")
rep('else (1500 if target==2048 else 800)','else 800')
rep("print(stamp(),n,'starting'", "log(stamp(),n,'starting'")
rep("print(stamp(),n,'verified'", "log(stamp(),n,'verified'")
s+=Path('gate.py').read_text()
with open('manage20.py','x') as f:f.write(s)
