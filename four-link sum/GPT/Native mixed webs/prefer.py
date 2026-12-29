from symmetric import *
if __name__=='__main__':
    jobs=[(tuple(z['S']),z['r'],z['cut'],z['maxsp'],z['R']) for z in map(json.loads,open('symmetric.jsonl'))]
    jobs += [((1,2,3,4),.85,2.04,4.1,4.),((1,2,3),.95,2.23,3.7,4.),((1,2,3,4,5,6),.75,1.95,4.1,4.)]
    with open('prefer.jsonl','x') as out:
        for j in jobs:
            z=solve(*j,prefer=True)
            out.write(json.dumps(z or dict(job=j,empty=True))+'\n');out.flush()
