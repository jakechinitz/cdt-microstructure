"""One-shot read-only companion. Exits after scoring, process exit or 24 hours."""
import time,json,sys,os,subprocess
from pathlib import Path
import psutil
here=Path(__file__).resolve().parent
run=Path('C:/cdt_phase_test/ordinary3_Grown32k01')
def main():
    pid=json.loads((run/'launch.json').read_bytes())['pid']
    deadline=time.monotonic()+86400
    print('Watching for the ordinary 32k scores',pid,flush=True)
    while time.monotonic()<deadline:
        f=next(run.glob('score_*/results.json'),None)
        if f and (run/'complete.json').exists():
            try:
                s=json.loads(f.read_bytes())
                assert set(s['branches'])=={'web1','web2'}
            except json.JSONDecodeError:
                time.sleep(3);continue
            if not (here/'distance32_final.json').exists():
                subprocess.run([sys.executable,'-B','distance32.py','final'],cwd=here,check=True)
            print('Separate diagnostic ready',flush=True)
            return
        if not psutil.pid_exists(pid):
            print('Production process ended without available marks',flush=True)
            return
        time.sleep(120)
    print('Time limit reached',flush=True)
if __name__=='__main__':main()
