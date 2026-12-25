"""Runs every job in the list, a few at a time, at low priority. Safe to stop and start again."""
import os,sys,time,subprocess,shutil
import common as C
exe=os.path.join(C.ROOT,"tools","web_fast.exe") if os.name=="nt" else os.path.join(C.ROOT,"web_lin")
def cmd(j,d): return [exe,os.path.join(C.ROOT,"webs",j["web"]),j["K"],j["copies"],j["ticks"],"0.388",j["scale"],j["seed"],d]
lock=os.path.join(C.ROOT,"RUNNING.txt")
if os.path.exists(lock) and time.time()-os.path.getmtime(lock)<90: print("Already running in another window."); sys.exit()
os.makedirs(C.RUNS,exist_ok=True)
t=os.path.join(C.RUNS,"_selftest"); shutil.rmtree(t,ignore_errors=True); os.makedirs(t,exist_ok=True)
for f in os.listdir(t): os.remove(os.path.join(t,f))
p=subprocess.run(cmd(dict(web="flat138.txt",K="2",copies="10",ticks="1",scale="1",seed="5"),t),capture_output=True,text=True)
if p.returncode or "done" not in p.stdout: print("SELF TEST FAILED. Nothing started.",p.returncode,p.stdout,p.stderr); sys.exit(1)
print("self test ok")
for j in C.jobs():
    s=os.path.join(C.RUNS,j["name"],"STOP")
    if os.path.exists(s): os.remove(s)
pa=os.path.join(C.ROOT,"PAUSE")
if os.path.exists(pa): os.remove(pa)
slots=int(sys.argv[1]) if len(sys.argv)>1 else max(1,min(12,(os.cpu_count() or 4)-1))
print(slots,"runs at a time. Leave this window open. PAUSE.bat stops everything safely.",flush=True)
live={};fails={}
while True:
    for n in list(live):
        if live[n].poll() is not None:
            if live[n].returncode: fails[n]=fails.get(n,0)+1; print(n,"stopped with code",live[n].returncode,flush=True)
            del live[n]
    pausing=os.path.exists(pa)
    if pausing:
        for n in live: open(os.path.join(C.RUNS,n,"STOP"),"w").close()
        if not live: print("Paused. Everything is saved."); break
    else:
        todo=[j for j in C.jobs() if not C.done(j["name"]) and j["name"] not in live and fails.get(j["name"],0)<2]
        for j in todo[:max(0,slots-len(live))]:
            d=os.path.join(C.RUNS,j["name"]); os.makedirs(d,exist_ok=True)
            live[j["name"]]=subprocess.Popen(cmd(j,d),stdout=open(os.path.join(d,"log.txt"),"a"),stderr=subprocess.STDOUT,creationflags=0x4000 if os.name=="nt" else 0)
            print(time.strftime("%H:%M"),"started",j["name"],flush=True)
        if not live and not todo: print("All finished."); break
    open(lock,"w").write(time.ctime())
    try: open(os.path.join(C.ROOT,"STATUS.txt"),"w").write(time.ctime()+"\n"+C.status())
    except OSError: pass
    time.sleep(10)
open(os.path.join(C.ROOT,"STATUS.txt"),"w").write(time.ctime()+"\n"+C.status())
if os.path.exists(lock): os.remove(lock)
