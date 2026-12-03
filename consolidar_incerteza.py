"""Paired Monte Carlo across tap positions; Wilson intervals quantify sampling error only."""
import numpy as np
import pandas as pd
from gemeo_trafo_sim import *
d=read_profiles(ROOT/'cenarios_24h.csv');normal=d[d.cenario=='C1'];m=pd.concat([monte_carlo(g,t,300,normal=normal) for c,g in d.groupby('cenario') for t in [0,-1]],ignore_index=True);m['backend']='numpy';m.to_csv(ROOT/'resultados/monte_carlo_amostras.csv',index=False)
rows=[]
for (c,t),g in m.groupby(['cenario','tap']):
    n=len(g);p=g.violacao_140.mean();z=1.959964;den=1+z*z/n;mid=(p+z*z/(2*n))/den;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den;qs=g.pico_admissivel_mva.quantile([.05,.5,.95]);rows.append(dict(cenario=c,tap=t,amostras=n,prob_violacao_140=p,wilson95_low=max(0,mid-half),wilson95_high=min(1,mid+half),pico_p05=qs.iloc[0],pico_p50=qs.iloc[1],pico_p95=qs.iloc[2],hotspot_p05=g.hotspot_max.quantile(.05),hotspot_p50=g.hotspot_max.median(),hotspot_p95=g.hotspot_max.quantile(.95),age_kraft_median=g.loc[g.kraft,'envelhecimento_h'].median(),age_stabilized_median=g.loc[~g.kraft,'envelhecimento_h'].median(),backend='numpy'))
r=pd.DataFrame(rows);r.to_csv(ROOT/'resultados/monte_carlo_resumo.csv',index=False);print(r.to_string(index=False))
