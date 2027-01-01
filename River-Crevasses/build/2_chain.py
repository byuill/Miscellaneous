import json,numpy as np
from pyproj import Transformer
T=Transformer.from_crs(4326,26915,always_xy=True)
g=json.load(open('net.json'))['features']; L=[]
for k in g:
    a=k['attributes']
    if a['RIVERNAME']!='MISSISSIPPI RIVER': continue
    p=np.array([q for s in k['geometry']['paths'] for q in s]); x,y=T.transform(p[:,0],p[:,1]); L.append((min(a['AMILE'],a['BMILE']),max(a['AMILE'],a['BMILE']),a['LINKNAME'],np.c_[x,y]))
L.sort(key=lambda k:k[0]); m=[k for k in json.load(open('miles.json')) if k[3]=='MI']; mi=np.array([k[0] for k in m]); mx,my=T.transform([k[1] for k in m],[k[2] for k in m]); M=np.c_[mx,my]; out=[M[mi==0][0]]
for a,b,n,p in L:
    d0,d1=np.hypot(*(p[0]-out[-1])),np.hypot(*(p[-1]-out[-1])); p=p if d0<d1 else p[::-1]; print(a,b,n,len(p),'gap',round(min(d0,d1)))
    if min(d0,d1)<6000 or a<2: out.extend(p)
P=np.array(out); P=P[np.r_[True,np.hypot(*np.diff(P,axis=0).T)>1]]; s=np.r_[0,np.cumsum(np.hypot(*np.diff(P,axis=0).T))]; 
from scipy.spatial import cKDTree
d,i=cKDTree(P).query(M); ok=d<700; print('markers near the line',ok.sum(),len(mi),'far',mi[~ok][:20]); print(s[-1]/1609.344, [(int(a),round(s[j]/1609.344,1)) for a,j,o in zip(mi,i,ok) if o and a%40==0])
np.savez('chain.npz',P=P,s=s,mile=mi[ok],ms=s[i[ok]])
