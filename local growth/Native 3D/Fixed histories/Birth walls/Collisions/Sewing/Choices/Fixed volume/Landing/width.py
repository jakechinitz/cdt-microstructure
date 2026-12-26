from evaluate import *
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        r=trial(n,[o],str(n)+str(n+1),16+3*n,['claude'])
        with (folder/datetime.now().strftime('wide_'+str(n)+'_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(r,f)
        gc.collect()
