from memory import *
import assessment as a
def get(name):
 p=base/name;s=int((p/'start_sweep.txt').read_text())
 return [dict(x,since=x['sweep']-s)for x in map(json.loads,open(p/'op2_log.jsonl'))]
def main():
 report={}
 for pre,post in [('C15','M64'),('C40','R64')]:
    train=a.select(get(pre),100000,300000);test=a.select(get(post),100000,300000)
    I=a.R.a.arcs(train)[0]
    def windows(q):return np.array(a.R.A3.windows(a.R.A3.profile(q,I)))
    za=windows(train);k=int(np.argmax(abs(za)));z=float(np.sign(za[k]))
    d=base/post
    source=d/read(d/'cfg.json')['input']
    b=geom(source,train[-1]); end=geom(d/'snapshots/state_1100000.json.gz',test[-1])
    assert b['sha']==train[-1]['state_sha256']
    def leader(g,t):
        idx=np.flatnonzero(g['ticks']==t)
        return int(g['ids'][idx[np.argmax(g['c'][idx])]])
    v=[dict(layer=i,high=z*(-1)**I.index(i)==1,original=leader(b,i),final=leader(end,i)) for i in I[k:k+8]]
    report[post]=dict(from_run=pre,initial=float(z*za[k]),later=float(z*windows(test)[k]),leaders=v,comparison=loss(b,end))
    print(post,report[post])
 with open('controls.json','x')as f:json.dump(report,f,indent=1)
if __name__=='__main__':main()
