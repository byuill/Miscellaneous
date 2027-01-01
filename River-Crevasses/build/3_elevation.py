"""Fetch NOAA NCEI 1/9 arc-second topobathy (NAVD88) in 0.02 degree tiles within 1.8 km of the river."""
import json,urllib.request,urllib.parse,numpy as np,os,sys,time
from concurrent.futures import ThreadPoolExecutor
from pyproj import Transformer
c=np.load('chain.npz'); s=np.arange(0,312.5*1609.344,150); x=np.interp(s,c['s'],c['P'][:,0]); y=np.interp(s,c['s'],c['P'][:,1]); I=Transformer.from_crs(26915,4326,always_xy=True); S=set()
for a in range(0,360,30):
    for r in (0,900,1800):
        lo,la=I.transform(x+r*np.cos(np.radians(a)),y+r*np.sin(np.radians(a))); S|=set(zip(np.floor(lo/.02).astype(int).tolist(),np.floor(la/.02).astype(int).tolist()))
S=sorted(S); print(len(S),'tiles',flush=True)
U='https://gis.ngdc.noaa.gov/arcgis/rest/services/DEM_mosaics/DEM_all/ImageServer/exportImage?'; rule=json.dumps(dict(mosaicMethod='esriMosaicAttribute',sortField='LowPS',sortValue='0',ascending=True,where="Name LIKE 'ncei19%'"))
def get(t):
    i,j=t; f=f'dem/{i}_{j}.npy'
    if os.path.exists(f): return 0
    q=dict(bbox=f'{i*.02:.4f},{j*.02:.4f},{(i+1)*.02:.4f},{(j+1)*.02:.4f}',bboxSR=4326,imageSR=4326,size='648,648',format='bsq',pixelType='F32',interpolation='RSP_BilinearInterpolation',mosaicRule=rule,f='image')
    for k in range(4):
        try:
            with urllib.request.urlopen(U+urllib.parse.urlencode(q),timeout=120) as r: b=r.read()
            if len(b)<648*648*4: raise ValueError(b[:150])
            a=np.frombuffer(b[:648*648*4],'<f4').reshape(648,648); a=np.where((a>-200)&(a<300),a,np.nan); np.save(f+'.tmp.npy',np.where(np.isfinite(a),np.round(a*100),-32768).astype('i2')); os.rename(f+'.tmp.npy',f); return 1
        except Exception as e: err=e; time.sleep(3*(k+1))
    print('fail',t,repr(err)[:200],flush=True); return -1
if len(sys.argv)>1: S=S[::len(S)//3]
t0=time.time()
with ThreadPoolExecutor(4) as p:
    for n,k in enumerate(p.map(get,S)):
        if n%100==0: print(n,k,round(time.time()-t0),flush=True)
print('done',round(time.time()-t0))
