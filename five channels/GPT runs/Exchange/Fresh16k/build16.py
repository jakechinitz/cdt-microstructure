from clearance import *
import subprocess as sp
import mesh16
exe=src.parent/'cdt4z.exe'
def build():
    check(read(base/'clearance.json')['ok'],'size')
    check(d.sha(exe)==read(base.parent.parent/'manifest.json')['engine_hash'],'H executable')
    d.safety()
    builds=[]
    for seed,box in [(16171,(1,1,1,2)),(16399,(1,1,2,2))]:
        s,stats=mesh16.make(seed,box)
        p=base/f'fresh{seed}.json'
        body=json.dumps(s).encode()
        if p.exists():check(body==p.read_bytes(),'unexpected state')
        else:
            with p.open('xb') as f:f.write(body)
        a=json.loads(sp.check_output([str(exe),'audit',str(p),'--links'],creationflags=sp.CREATE_NO_WINDOW|sp.IDLE_PRIORITY_CLASS))
        check(a['verify_ok'] and a['links_checked'] and a['link_failures']==a['foliation_slice_defects']==a['euler_char']==0,'H audit')
        check(a['N41']==16000 and a['N32']==12160 and a['volume_profile']==[400]*40,'geometry')
        g=d.load_start(p);g.audit()
        check(g.info()['V']==a['volume_profile'] and max(g.info()['O'])==a['max_vertex_order'],'library')
        d.write(base/f'audit{seed}.json',a)
        builds.append(dict(seed=seed,box=box,file=p.name,sha256=d.sha(p),N0=a['N0'],N41=a['N41'],N32=a['N32'],peak=a['max_vertex_order']))
    check(builds[0]['N0']!=builds[1]['N0'],'independent combinatorics')
    d.write(base/'meshes.json',builds);print(builds)
if __name__=='__main__':build()
