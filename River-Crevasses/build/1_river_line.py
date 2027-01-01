import json,urllib.request,urllib.parse
import numpy as np
A='https://services7.arcgis.com/n1YM8pTrFmm7L4hs/arcgis/rest/services/'
def get(u,**q):
    with urllib.request.urlopen(u+'?'+urllib.parse.urlencode(q),timeout=90) as r: return json.load(r)
box=dict(geometry='-91.9,28.85,-89.0,31.2',geometryType='esriGeometryEnvelope',inSR=4326,outSR=4326,f='json')
q=get(A+'usace_river_mile_markers/FeatureServer/0/query',where="RIVER_NAME LIKE '%ISSISSIPPI%'",outFields='MILE,RIVER_NAME,RIVER_CODE,SOURCE',**box); m=[(k['attributes']['MILE'],k['geometry']['x'],k['geometry']['y'],k['attributes']['RIVER_CODE']) for k in q['features']]; m.sort(); print(len(m),m[:3],m[-3:],{k[3] for k in m}, q['features'][0]['attributes'])
json.dump(m,open('miles.json','w'))
g=get(A+'Waterway_Networks/FeatureServer/1/query',where="RIVERNAME LIKE '%ISSISSIPPI%' OR LINKNAME LIKE '%ISSISSIPPI%'",outFields='LINKNAME,RIVERNAME,AMILE,BMILE',**box); print(len(g['features']),[list(k['attributes'].values()) for k in g['features']][:6], sum(len(p) for k in g['features'] for p in k['geometry']['paths'])); json.dump(g,open('net.json','w'))
