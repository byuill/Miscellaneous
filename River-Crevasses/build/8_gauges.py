import pandas as pd,numpy as np,csv
S=pd.read_pickle('/tmp/river/stages.pkl'); q=pd.read_pickle('/tmp/river/q.pkl'); S=S.reindex(q.index); q=q.rolling(3,center=True,min_periods=1).mean(); S=S['2015-07':'2022']; q=q['2015-07':'2022']
S[63.0]=S[63.0].where(S[63.0]<12); S[93.0]=S[93.0].where(S[93.0]<16); S[139.0]=S[139.0].where((S[139.0]-S[127.0]).between(.3,4)); S[314.0]=S[314.0].where(S[314.0]>S[302.0])
shut=pd.Series(True,index=q.index)
for a,b in (('2016-01-10','2016-02-06'),('2018-03-08','2018-04-04'),('2019-02-27','2019-04-16'),('2019-05-10','2019-08-01'),('2020-04-03','2020-05-06')): shut[a:b]=False
steady=(abs(q.diff(3))<.05*q)&(abs(q.shift(-3)-q)<.05*q); rows=[]
for lo in range(14000,36000,2000):
    k=(q>=lo)&(q<lo+2000)&shut&steady; 
    if k.sum()<5: print(lo,k.sum()); continue
    t=S[k].median(); n=S[k].notna().sum(); print(lo,int(k.sum()),round(q[k].mean()),t.round(1).tolist())
    for g in S.columns:
        if n[g]>=5: rows.append(('closed',round(q[k].mean()),0,g,round(t[g],2),int(n[g])))
Q=pd.read_pickle('/tmp/river/q.pkl'); A=pd.read_pickle('/tmp/river/stages.pkl').reindex(Q.index); A[63.0]=A[63.0].where(A[63.0]<12); A[139.0]=A[139.0].where((A[139.0]-A[127.0]).between(.3,4)); A[314.0]=A[314.0].where(A[314.0]>A[302.0])
for y,a,b,o in ((2011,'2011-05-17','2011-05-23',316e3),(2016,'2016-01-17','2016-01-21',203e3),(2018,'2018-03-17','2018-03-21',196e3),(2019,'2019-03-10','2019-03-20',213e3),(2020,'2020-04-14','2020-04-20',81e3)):
    t=A[a:b].median()
    for g in A.columns:
        if np.isfinite(t[g]): rows.append((str(y),round(Q[a:b].mean()),round(o*.028316847),g,round(t[g],2),int(A[a:b][g].notna().sum())))
with open('/home/claude/miscellaneous/River-Crevasses/data/gauges.csv','w') as f:
    w=csv.writer(f); w.writerow(['case','flow_baton_rouge_m3s','spillway_m3s','river_mile','level_ft','days']); w.writerows(rows)
