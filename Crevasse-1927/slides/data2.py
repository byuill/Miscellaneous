import sys,json,numpy as np
sys.path[:0]=['/home/claude/miscellaneous/River-Crevasses']
from river import *; import tune
R=River(); o=json.load(open(HERE/'data/sweeps.json')); q=1.5e6*CFS; out={}; miles=np.arange(228,8,-4.)
S={}
for m in (200.,150.,105.,60.):
    r=R.solve(np.array([q,q]),fixed=[(m,np.array([0.,250e3*CFS]))]); d=(r['level'][:,0]-r['level'][:,1])/FT; S[int(m)]=[round(float(np.interp(x,R.mile,np.convolve(d,np.ones(9)/9,'same'))),2) for x in miles]
out['place']=dict(miles=miles.astype(int).tolist(),s=S)
out['tight']=[(0,o['nothing_open']['miles_under_2ft'])]+[(d['mile'],d['miles_under_2ft'],d['lowered_ft']['New Orleans']) for d in o['same_flow_250k']]
out['many']=[(d['count'],round(d['taken_cfs']/1e3),d['lowered_ft']['New Orleans']) for d in o['how_many'] if d['total_m']==2000 and d['gap_miles']==10]
# keep the count sweep (first four) apart from the spacing sweep
out['many']=out['many'][:4]; out['gap']=[(d['gap_miles'],round(d['taken_cfs']/1e3)) for d in o['how_many'] if d['total_m']==2000 and d['count']==4][1:]
P={}
for y in ('2011','2016','2018','2019','2020'):
    t=[d for d in tune.rows() if d['case']==y and 40<d['mile']<180]; r=R.solve(t[0]['flow'],fixed=[(128.,t[0]['out'])]); P[y]=[(d['ft'],round(float(R.at(r['level'],d['mile'])[0]/FT),1)) for d in t]
out['test']=P; json.dump(out,open('/home/claude/deck/d2.json','w')); print(out['many'],out['gap'],out['tight'])
