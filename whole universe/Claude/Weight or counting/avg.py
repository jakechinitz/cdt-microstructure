import subprocess,re,sys
for s in sys.argv[1:]:
    o=subprocess.run(['python3','seg.py']+['%s_%d.txt'%(s,q) for q in range(3,7)],capture_output=True,text=True).stdout.split('\n')[:-1]
    g=lambda k:[float(re.search(k,l).group(1)) for l in o]
    m=lambda x:sum(x)/len(x)
    print('%-7s last four looks: pieces %.0f necks %.0f largest %s mean %.0f%% | its busiest point holds %.0f%%'%(s,m(g(r'pieces +(\d+)')),m(g(r'necks +(\d+)')),[int(x) for x in g(r'largest +(\d+)%')],m(g(r'largest +(\d+)%')),m(g(r'holds (\d+)%'))))
