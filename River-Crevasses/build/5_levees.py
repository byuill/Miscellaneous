import numpy as np
from scipy.signal import find_peaks
from scipy.ndimage import median_filter, gaussian_filter1d
d=np.load('sect.npz'); Z=d['Z'].astype(float); o=d['off']; m=d['mile']; n=d['n']; P=d['P']; N=len(Z)
up=np.gradient(P,axis=0); side=np.sign(up[:,0]*n[:,1]-up[:,1]*n[:,0]); print('side sign',np.unique(side))   # + : n points to the left when looking upstream = right bank looking downstream
for k in range(N):
    z=Z[k]; b=~np.isfinite(z); z[b]=np.interp(o[b],o[~b],z[~b])
mid=np.argmin(np.where(abs(o)<350,Z,99),1); crest=np.full((N,2),np.nan); where=np.full((N,2),np.nan); rel=np.full((N,2),np.nan)
for k in range(N):
    for s in (0,1):
        z=Z[k][mid[k]:] if s else Z[k][:mid[k]+1][::-1]; x=(o[mid[k]:] if s else o[:mid[k]+1][::-1]); bank=np.argmax(z>-.5) if (z>-.5).any() else 0
        q=z[bank:]; pk,pr=find_peaks(q,prominence=1.3,width=(1,25))
        if len(pk)==0: continue
        ok=q[pk]>=np.percentile(q,60)+1.0; pk,prm=pk[ok],pr['prominences'][ok]
        if len(pk)==0: continue
        top=q[pk].max(); j=pk[q[pk]>=top-.5][0]; crest[k,s]=q[j]; where[k,s]=x[bank+j]
# along the river: drop sections that disagree with their neighbours
have=np.isfinite(crest); C=np.full((N,2),np.nan); X=np.full((N,2),np.nan); share=np.zeros((N,2))
for s in (0,1):
    for k in range(N):
        a,b=max(0,k-10),min(N,k+11); v=crest[a:b,s]; share[k,s]=np.isfinite(v).mean()
        if share[k,s]>.45: C[k,s]=np.nanmedian(v)
    jump=abs(crest[:,s]-C[:,s])<1.0; w=np.where(jump,where[:,s],np.nan); i=np.flatnonzero(np.isfinite(w)); X[:,s]=np.interp(np.arange(N),i,w[i])
for a in range(0,313,12):
    k=np.argmin(abs(m-a)); print(f'{a:4d} left {C[k,0]:.1f} at {X[k,0]:.0f} share {share[k,0]:.2f} | right {C[k,1]:.1f} at {X[k,1]:.0f} share {share[k,1]:.2f}   bed {Z[k].min():.0f}')
np.savez('levee.npz',C=C,X=X,share=share,raw=crest,where=where,side=side,Z=Z,mid=mid)
