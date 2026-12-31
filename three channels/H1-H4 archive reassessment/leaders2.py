"""Exploratory follow-up on the hubs in the two persistent regions. No chain steps."""
from memory import *
def main():
 hist=read(Path('readings.json'))['runs']
 blobs=base.parents[1]/'starts'
 low=read(blobs/'blob_8k_k80.json')['vtime'];n3=read(blobs/'N3_s170k.json')['vtime']
 report={}
 for name in ['H3','H4']:
    d=base/name; a=int((d/'start_sweep.txt').read_text())
    rows={x['sweep']-a:x for x in map(json.loads,open(d/'op2_log.jsonl'))}
    f=d/read(d/'cfg.json')['input']
    states={t:geom(f if t==0 else d/'snapshots'/f'state_{a+t}.json.gz',rows.get(t)) for t in [0,10000,590000]}
    def champ(g,layer):
        ix=np.flatnonzero(g['ticks']==layer);u=ix[np.argmax(g['c'][ix])]
        return int(g['ids'][u]),int(g['c'][u])
    def env(g,id):
        q=g['A'];z=q[(q==id).any(axis=1)]
        return [set(np.unique(z).tolist())-{id},set(map(bytes,z))]
    v=[]
    for j,layer in enumerate(hist[name]['fixed_arc']):
        win={t:champ(g,layer) for t,g in states.items()}
        root=win[0][0];early=env(states[10000],root);late=env(states[590000],root)
        record=dict(layer=layer,high=(hist[name]['sign']*(-1)**(hist[name]['arc'].index(layer))==1),champ=win,
          parent_in_blob=low.get(str(root))==layer,parent_in_N3=n3.get(str(root))==layer,
          before=len(early[0]),after=len(late[0]),overlap=len(early[0]&late[0]),same_simplices=len(early[1]&late[1]))
        v.append(record)
        print(name,layer,record['high'],record['parent_in_blob'],win,record['overlap'],record['before'],record['after'],flush=True)
    report[name]=v
    del states
 with open('leaders.json','x')as f:json.dump(report,f,indent=1)
if __name__=='__main__':main()

