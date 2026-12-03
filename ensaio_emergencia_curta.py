"""Controlled sensitivity: 7.5 MVA emergency of different durations, no operational permission."""
import numpy as np
import pandas as pd
from gemeo_trafo_sim import *
d=read_profiles(ROOT/'cenarios_24h.csv');normal=d[d.cenario=='C1'];rows=[]
for duration in [.5,1.,2.,4.5]:
    g=normal.copy();g['cenario']='C2';start=19-duration/2;end=19+duration/2;ramp=min(.75,duration/4);block=7.5*np.clip(np.minimum((g.hora-start)/ramp,(end-g.hora)/ramp),0,1)
    g['p_mw']+=block*FP;g['q_mvar']+=block*np.sqrt(1-FP**2)
    for tap in [0,-1]:
        v=summary(simulate(g,tap,normal=normal));v['duracao_h']=duration;v['rampa_h']=ramp;rows.append(v)
pd.DataFrame(rows).to_csv(ROOT/'resultados/emergencia_curta.csv',index=False)
