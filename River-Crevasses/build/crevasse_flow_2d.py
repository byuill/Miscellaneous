import sys; sys.path.insert(0,'/home/claude/miscellaneous/Crevasse-1927')
import fine,numpy as np
for W in (150,300,600,1070,2000):
  for floor in ((1.5,) if W not in (300,1070) else (1.5,2.5,.5)):
    r=fine.run(f'/tmp/river/rate',threads=1,parent='/tmp/cre/final2',cell=50.,frame=2.,days=12.,first=float(W),blasted=float(W),floor=floor,clay_rate=0.,soil_rate=0.,cave=0.)
    l=r['log']; 
    for d in (4,8,12): k=l[np.argmin(abs(l[:,0]-d))]; H=k[4]-floor; print(W,floor,d,'width',k[2],'Q',round(k[1]),'river',round(k[4],2),'tail',round(k[5],2),'C=',round(k[1]/(k[2]*H**1.5),2),flush=True)
