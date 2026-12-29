"""Read-only endpoint scoring for the authorized continuation."""
from continue16_frozen import *
from read_pair16_v2 import interpret,agree
def main():
    design=read(OUT/'design.json');freeze=read(OUT/'common_frozen.json')
    check(d.sha(OUT/'common_frozen.json')==design['freeze'] and freeze['protocol']==d.sha(NOTE),'freeze identity')
    check(freeze['source_hash']==d.sha(SOURCE/'verified.json')==SOURCE_HASH and freeze['cp']==list(cp(K))==design['cp'],'endpoint')
    check(d.sha(PROTOCOL)==design['source_files'][PROTOCOL.name],'original scoring rules')
    short=list(lines(OUT/'gates.jsonl'));long=list(lines(OUT/'long.jsonl'))
    if not (OUT/'complete.json').exists():
        print('Still pending. Completed 5k and 20k intervals',len(short),len(long))
        for series in (short,long):
            if series:print(series[-1]['end'],series[-1]['offsets'])
        return
    done=read(OUT/'complete.json')
    check(done['gates']==d.sha(OUT/'gates.jsonl') and done['long']==d.sha(OUT/'long.jsonl') and done['cp']==design['cp'],'monitor files')
    check(len(short)==40 and len(long)==10 and done['end']==PROD,'length')
    w=[[],[]];buf=[];lb=[];prev=None;old=None
    for i,r in enumerate(lines(OUT/'measurement'/'profiles.jsonl'),1):
        s=i*4
        check(r['sweeps']==s and r['k4']==K,'sweep or k4')
        buf.extend(r['counts']);lb.extend(r['counts'])
        if s%5000==0:
            prev=report(buf,K,s,prev);buf=[]
            check(all(short[s//5000-1][key]==value for key,value in prev.items()),'short diagnostic')
        if s%20000==0:
            old=long_report(lb,s,old);lb=[]
            check(old==long[s//20000-1],'long diagnostic')
        if s%200==0 and s>100000:
            for j,x in enumerate(r['slots']):
                check(j==x['id'],'web order')
                w[j].append(dict(since=s,**x))
    check(s==PROD,'incomplete')
    flags=[r['end'] for r in short if not r['here'] or any(not t['ok'] for t in r['between'])]
    wide=[r['end'] for r in long if not r['volume_ok'] or any(not t['ok'] for t in r['between']+r['inner'])]
    results=[interpret(x) for x in w]
    mismatch=[key for key in results[0]['est'] if not agree(*(v['est'][key] for v in results))]
    screen=not any(t>100000 for t in flags) and not mismatch and all(r['clean'] and r['compatible'] and r['single'] and not r['drift'] for r in results)
    print(json.dumps(dict(k4=K,original_calibration_passed=False,short_flags=flags,long_flags=wide,webs=results,mismatch=mismatch,preliminary_screen_only=screen),indent=2,default=lambda x:x.item()))
if __name__=='__main__':main()
