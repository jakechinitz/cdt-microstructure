from assess import *
from strict import check_one
from verify_clocks import verify as integer
from curved import fit
if __name__=='__main__':
    a,b=measure(512,32000,0)
    save('long_averages.csv',a);save('long_rhat.csv',[b])
    certificates=[];vr=[];ck=[]
    for s in names:
        old=f'u512_{s}_16000_0'
        new=f'u512_{s}_32000_0'
        assert Path(new+'.csv').read_bytes().startswith(Path(old+'.csv').read_bytes())
        for suffix in ('.txt','.wind'):
            assert Path(new+'_16000'+suffix).read_bytes()==Path(old+'_16000'+suffix).read_bytes()
        stem=new+'_32000'
        vr.append(verify(stem))
        ck.append(solve(stem))
        if check_one(stem) or fit(stem):
            certificates.append(integer(stem))
        else:print('not certified',stem)
    save('long_checks.csv',vr);save('long_clock.csv',ck)
    if certificates:save('long_certified.csv',certificates)
    print(certificates)
