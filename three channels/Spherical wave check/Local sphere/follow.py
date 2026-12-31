from reader import *
if __name__=='__main__':
    job=guard.limit()
    for k in times:
        for i in (0,1):
            a=folder/f'copy_{i}_{k}'
            until=time.monotonic()+600
            while not (a/'key.json').exists():
                assert time.monotonic()<until
                time.sleep(3)
            if not (a/'anonymous.json').exists():read_set(i,k)
