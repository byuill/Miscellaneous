import numpy as np,os
from pyproj import Transformer
from scipy.ndimage import gaussian_filter1d
I=Transformer.from_crs(26915,4326,always_xy=True); D={}
def dem(x,y):
    lo,la=I.transform(x,y); i=np.floor(lo/.02).astype(int); j=np.floor(la/.02).astype(int); out=np.full(x.shape,np.nan)
    for t in set(zip(i.ravel().tolist(),j.ravel().tolist())):
        if t not in D: f=f'dem/{t[0]}_{t[1]}.npy'; D[t]=np.load(f) if os.path.exists(f) else None
        if D[t] is None: continue
        k=(i==t[0])&(j==t[1]); c=np.clip(((lo[k]-t[0]*.02)/.02*648).astype(int),0,647); r=np.clip(((( t[1]+1)*.02-la[k])/.02*648).astype(int),0,647); v=D[t][r,c].astype(float); v[v==-32768]=np.nan; out[k]=v/100
    return out
c=np.load('chain.npz'); DS=200.; 
def resample(P,ds):
    s=np.r_[0,np.cumsum(np.hypot(*np.diff(P,axis=0).T))]; q=np.arange(0,s[-1],ds); return np.c_[np.interp(q,s,P[:,0]),np.interp(q,s,P[:,1])]
P=resample(c['P'][c['s']<314*1609.344],50.)
off=np.arange(-1800,1800.1,4.)
def normal(P,w):
    Q=np.c_[gaussian_filter1d(P[:,0],w,mode='nearest'),gaussian_filter1d(P[:,1],w,mode='nearest')]; t=np.gradient(Q,axis=0); t/=np.hypot(*t.T)[:,None]; return Q,np.c_[t[:,1],-t[:,0]]   # going upstream; right-hand side is the left bank looking downstream... signed later
for it in range(3):          # move the line to the middle of the deep channel
    Q,n=normal(P,5); Z=dem(Q[:,0][:,None]+n[:,0][:,None]*off,Q[:,1][:,None]+n[:,1][:,None]*off); mid=np.zeros(len(Q))
    for k in range(len(Q)):
        z=Z[k]; near=abs(off)<700; lo=np.nanpercentile(z[near],4); w=np.where(np.isfinite(z),np.clip((lo*.35)-z,0,None),0)*near if lo<-3 else 0*off; mid[k]=(w*off).sum()/w.sum() if np.sum(w)>0 else 0
    mid=gaussian_filter1d(mid,8); P=resample(Q+n*mid[:,None],50.); print(it,'moved',np.abs(mid).mean().round(),np.abs(mid).max().round(),len(P)*50/1609.344)
P=resample(np.c_[gaussian_filter1d(P[:,0],5,mode='nearest'),gaussian_filter1d(P[:,1],5,mode='nearest')],DS); Q,n=normal(P,1.5); Z=dem(Q[:,0][:,None]+n[:,0][:,None]*off,Q[:,1][:,None]+n[:,1][:,None]*off)
from scipy.spatial import cKDTree
m=np.interp(c['s'][np.linspace(0,len(c['s'])-1,0).astype(int)] if 0 else c['ms'],c['s'],c['P'][:,0]),np.interp(c['ms'],c['s'],c['P'][:,1]); d,i=cKDTree(P).query(np.c_[m]); o=np.argsort(i); i,mi=i[o],c['mile'][o]; keep=np.r_[True,(np.diff(i)>0)&(np.diff(mi)>0)]; mile=np.interp(np.arange(len(P)),i[keep],mi[keep]); last=i[keep][-1]; 
print(len(P),'sections',mile[:3],mile[-3:],'nan share',np.isnan(Z).mean())
np.savez('sect.npz',P=P,n=n,Z=Z.astype('f4'),off=off,mile=mile)
