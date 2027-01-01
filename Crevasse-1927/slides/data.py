import sys,json,csv,numpy as np
from PIL import Image
sys.path[:0]=['/home/claude/miscellaneous/Crevasse-1927']
import splay,fine,fine_film,fine_figure as F
from pathlib import Path
H=Path('/home/claude/miscellaneous/Crevasse-1927'); out={}
c=json.load(open('/tmp/cre/final2/compare.json')); i=np.argsort(c['distance_m']); out['cores']=dict(km=[round(c['distance_m'][k]/1000,1) for k in i],core=[c['core_cm'][k] for k in i],model=[c['model_cm'][k] for k in i])
q=np.loadtxt(H/'data/dynamite-daily.csv',delimiter=',',skiprows=1); q=q[q[:,0]<=182]; out['daily']=q.round(2).tolist()
a,b=splay.result('/tmp/cre/final2'),fine.result('/tmp/cre/f20')
for n,r in (('plan100',a),('plan20',b)): Image.fromarray(fine_film.plan(r,1400,1230)).save(f'img/{n}.png')
x,z,z0=F.arc(b,2300); _,zc,_=F.arc(a,2300); k=slice(None,None,5); out['cut']=dict(x=(x[k]/1000).round(2).tolist(),new=z[k].round(2).tolist(),old=z0[k].round(2).tolist(),coarse=zc[k].round(2).tolist())
json.dump(out,open('d1.json','w')); print({k:len(v) for k,v in out.items()})
