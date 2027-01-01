import sys; sys.path.insert(0,'/home/claude/miscellaneous/Crevasse-1927')
import fine,numpy as np
G=fine.ground
for sep in (600.,1200.,2000.):
    def ground(c,sep=sep):
        g=G(c); g['opening']={k:min(abs(s-sep/2),abs(s+sep/2)) for k,s in g['opening'].items()}; return g
    fine.ground=ground; import shutil; shutil.rmtree('/tmp/river/pair',ignore_errors=True)
    r=fine.run('/tmp/river/pair',threads=1,parent='/tmp/cre/final2',cell=50.,frame=2.,days=6.,first=300.,blasted=300.,floor=1.5,clay_rate=0.,soil_rate=0.,cave=0.); k=r['log'][-1]; print('two 300 m gaps',sep,'apart: width',k[2],'Q',round(k[1]),'river',round(k[4],2),flush=True)
