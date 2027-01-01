import numpy as np,pandas as pd,pickle
from matio import load_from_mat
m=load_from_mat('/tmp/river/in/low/mississippiBank/stageVariability.mat',raw_data=False)
s=m['miss_stage']; print(type(s),getattr(s,'shape',''),getattr(s,'dtype','')); mile=np.array(m['gaugeRM']).ravel(); out={}
for i in range(len(mile)):
    k=s.ravel()[i]; t=k['timeTable']; t=t if isinstance(t,pd.DataFrame) else t.ravel()[0]; c=t.iloc[:,-1].astype(float); out[float(mile[i])]=c; print(mile[i],len(c),c.index[0],c.index[-1],round(np.nanmin(c),2),round(np.nanmax(c),2))
pd.DataFrame({k:v[~v.index.duplicated()] for k,v in out.items()}).to_pickle('stages.pkl')
