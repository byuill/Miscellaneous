import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter
d=np.load('/tmp/river/sect.npz'); l=np.load('/tmp/river/levee.npz'); Z,o,m,P=l['Z'],d['off'],d['mile'],d['P']; N=len(m); raw,where,C,X,share,mid=l['raw'],l['where'],l['C'],l['X'],l['share'],l['mid']
bank=np.interp(m,(0,40,100,128,175,228,300,313),(.5,.8,2.5,3.5,5.5,7.5,11,11.5)); lv=np.arange(-3,26.01,.25); dx=o[1]-o[0]
Ac=np.zeros((N,len(lv)));Ab=Ac.copy();Kc=Ac.copy();Kb=Ac.copy();T=Ac.copy();edge=np.zeros((N,2)); crest=np.full((N,2),np.nan)
for s in (0,1):
    ok=abs(raw[:,s]-C[:,s])<1.2; v=np.where(ok,raw[:,s],np.nan); i=np.flatnonzero(np.isfinite(v)); f=np.interp(np.arange(N),i,v[i]); f=median_filter(f,5); crest[:,s]=np.where(share[:,s]>.45,f,np.nan)
for s in (0,1):
    for k in range(N):
        sg=-1 if s==0 else 1
        if share[k,s]>.45: edge[k,s]=X[k,s]; continue
        q=(o-o[mid[k]])*sg; above=np.flatnonzero((q>0)&(Z[k]>min(0,bank[k]-1))); 
        if len(above)==0: edge[k,s]=sg*1500; continue
        start=q[above].min(); w=(q>=start)&(q<=start+400); j=np.flatnonzero(w)[np.argmax(Z[k][w])]; edge[k,s]=o[j]
    edge[:,s]=median_filter(edge[:,s],7)
wid=np.zeros(N)
for k in range(N):
    a,b=edge[k]; w=(o>a)&(o<b); z=Z[k][w]; ch=z<bank[k]; wid[k]=(z<bank[k]).sum()*dx
    h=np.clip(lv[:,None]-z[None],0,None)
    Ac[k]=(h*ch).sum(1)*dx; Ab[k]=(h*~ch).sum(1)*dx; Kc[k]=((h**(5/3))*ch).sum(1)*dx; Kb[k]=((h**(5/3))*~ch).sum(1)*dx; T[k]=(h>0).sum(1)*dx
i=int((5+3)/.25); ref=median_filter(Ac[:,i],41); bad=(Ac[:,i]<.78*ref)|(Ac[:,i]>1.45*ref)|(wid<350); good=np.flatnonzero(~bad); print('replaced',bad.sum(),'of',N,np.unique(m[bad&(m<304)].round(0)))
for k in np.flatnonzero(bad):
    j=good[np.argmin(abs(good-k))]
    for Q_ in (Ac,Ab,Kc,Kb,T,wid): Q_[k]=Q_[j]
print('width pct',np.percentile(wid,[1,25,50,75,99])); print('area at 5 m pct',np.percentile(Ac[:,i],[1,25,50,75,99]))
for a in range(0,312,24): k=np.argmin(abs(m-a)); print(a,'width',round(wid[k]),'mean bed',round(bank[k]-Ac[max(0,k-10):k+10,int((round(bank[k]*4)/4+3)/.25)].mean()/wid[max(0,k-10):k+10].mean(),1))
Q=np.c_[gaussian_filter1d(P[:,0],3),gaussian_filter1d(P[:,1],3)]; t=np.gradient(Q,200.,axis=0); u=np.gradient(t,200.,axis=0); curve=t[:,0]*u[:,1]-t[:,1]*u[:,0]     # 1/m; >0: bends left going upstream, so the outside is on the right going upstream = left (east) bank
from pyproj import Transformer
lo,la=Transformer.from_crs(26915,4326,always_xy=True).transform(P[:,0],P[:,1])
keep=m<=304
f=lambda a:a[keep].astype('f4') if len(a)==N else a.astype('f4')
np.savez_compressed('data/river.npz',mile=f(m),lon=lo[keep],lat=la[keep],x=f(P[:,0]),y=f(P[:,1]),step=np.float32(200),level=f(lv),area_channel=f(Ac),area_bank=f(Ab),carry_channel=f(Kc),carry_bank=f(Kb),top=f(T),width=f(wid),bed=f(Z[:, :].min(1)),crest_west=f(crest[:,0]),crest_east=f(crest[:,1]),curve=f(curve))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as p
g,a=p.subplots(3,1,figsize=(18,13)); a[0].plot(m,crest[:,0],lw=.8,label='west/right'); a[0].plot(m,crest[:,1],lw=.8,label='east/left'); a[0].legend(); a[0].grid(); a[0].set_ylim(0,25); a[1].plot(m,Ac[:,i]); a[1].plot(m,wid*10,lw=.6); a[1].grid(); a[2].plot(P[:,0],P[:,1]); a[2].set_aspect('equal'); a[2].scatter(P[:,0],P[:,1],c=curve,s=4,cmap='coolwarm',vmin=-5e-4,vmax=5e-4); p.tight_layout(); p.savefig('/tmp/river/t.png',dpi=55)
land=np.full((N,2),np.nan)
for s in (0,1):
    sg=-1 if s==0 else 1
    for k in range(N):
        b=(o-edge[k,s])*sg; w=(b>120)&(b<700)
        if w.sum()>20: land[k,s]=np.median(Z[k][w])
    i=np.flatnonzero(np.isfinite(land[:,s])); land[:,s]=median_filter(np.interp(np.arange(N),i,land[i,s]),15)
for a in range(0,300,20): k=np.argmin(abs(m-a)); print(a,'land west/east',land[k].round(1),'crest',crest[k].round(1))
k=np.argmin(abs(m-81.5)); print('Caernarvon',land[k],crest[k],m[k])
d=dict(np.load('data/river.npz')); d.update(land_west=f(land[:,0]),land_east=f(land[:,1]),edge_west=f(edge[:,0]),edge_east=f(edge[:,1])); np.savez_compressed('data/river.npz',**d)
mm=m[keep]; cw,ce=crest[keep].T.copy(); wall_e=(mm>88.8)&(mm<104.2); wall_w=(mm>97.6)&(mm<98.5)
def tidy(c,wall):
    v=c.copy(); ok=np.isfinite(v)&~wall; i=np.flatnonzero(ok); g=np.interp(np.arange(len(v)),i,v[i]); g=median_filter(g,15); a,b=np.flatnonzero(wall)[[0,-1]]; g[a:b+1]=np.linspace(np.median(g[a-16:a]),np.median(g[b+1:b+17]),b-a+1); return np.where(np.isfinite(c)|wall|((mm>45)&(mm<231)),g,np.nan)
cw,ce=tidy(cw,wall_w),tidy(ce,wall_e); ce[mm<44.5]=np.nan; cw[mm>231.]=np.nan; ce[mm>229.]=np.nan          # no levee on the east bank below mile 44; upriver of Baton Rouge the lines are broken by bluffs
d.update(crest_west=f(cw) if 0 else cw.astype('f4'),crest_east=ce.astype('f4'),assumed_west=wall_w,assumed_east=wall_e); np.savez_compressed('data/river.npz',**d)
