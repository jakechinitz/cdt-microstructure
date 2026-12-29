from launch_t import *
if __name__=='__main__':
    if 'trace' in sys.argv:parallel([(i,'trace',-1,1,2500,284130) for i in range(4)])
    for tag,scale in [('short',1),('long',10)]:
        if tag in sys.argv:parallel([(i,tag+label,m,32,r*scale,(284150 if scale==1 else 284160)+10*m) for i in range(4) for label,m,r in [('Old',0,10),('New',1,24000)]])
