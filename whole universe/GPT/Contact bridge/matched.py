from launch import *
if __name__=='__main__':
    parallel([('m'+str(i)+'_'+['plain','touch'][j]+'_on',-1,6000,1,460122+i,2,1024,str(old/('witness'+str(j)+'_0'))) for i in range(2) for j in range(2)])
    parallel([('stress'+str(i),-1,1000,1,8230+i,-3,1024,str(old/'witness0_0')) for i in range(2)])
