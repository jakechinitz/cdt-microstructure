from symmetric import *
if __name__=='__main__':
    with open('count_ties.jsonl','x') as out:
        for j in [((1,2,3,4),.75,1.95,4.1,4.),((1,2,3),.88,2.16,3.7,4.),((1,2,3,4,5,6,7),.75,1.95,4.1,4.),((1,2,3,4),.85,2.04,4.1,4.)]:
            z=solve(*j,cap=10)
            out.write(json.dumps(z or dict(job=j,empty=True))+'\n');out.flush()
