from suite import *
if __name__=='__main__':
    path=folder/('extension_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')+'.jsonl')
    with path.open('x') as out:
        for name,n,T,spots in cases:
            if name!='later':continue
            r=run(name,n,T+9,spots)
            print(json.dumps(r),file=out,flush=True)
            print(r['name'],r['pass_basic'],r['full_score'],r['scores'])
