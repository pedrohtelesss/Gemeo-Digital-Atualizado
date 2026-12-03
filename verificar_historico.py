"""Sensitivity and regression checks for the historical study."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from estudo_anual import continuous, eval_case, read_sources
from gemeo_trafo_sim import thermal, TAPS, MODELS

def main():
    p=argparse.ArgumentParser();p.add_argument('--inmet',default='data/2025.zip');p.add_argument('--ons',default='data/CURVA_CARGA_2025.csv');p.add_argument('--out',default='resultados_historicos');a=p.parse_args();out=Path(a.out)
    top,hot=continuous(np.ones(25),np.full(25,20.));np.testing.assert_allclose(top,72,atol=1e-10);np.testing.assert_allclose(hot,98,atol=1e-10)
    # Compare same constant forcing and initial steady state against V5 periodic RK4.
    o,h,_=thermal(np.ones(96),np.full(96,20.));np.testing.assert_allclose(top,o,atol=1e-10);np.testing.assert_allclose(hot,h,atol=1e-10)
    rows=[]
    for tz in ['America/Sao_Paulo','UTC','America/Manaus']:
        d,m=read_sources(a.inmet,a.ons,tz)
        for tap in [-2,-1,0]:
            r,_,_=eval_case(d,m['ons_reference_peak_mw'],20,tap,'PQ');rows.append(dict(timezone=tz,temperature_adjustment=0,**r))
    d,m=read_sources(a.inmet,a.ons,'America/Sao_Paulo');
    for adjustment in [-2,2]:
        t=d.temp_used_c.to_numpy()+adjustment*d.temp_interpolated.to_numpy()
        r,_,_=eval_case(d,m['ons_reference_peak_mw'],20,0,'PQ',temp=t);rows.append(dict(timezone='America/Sao_Paulo',temperature_adjustment=adjustment,**r))
    pd.DataFrame(rows).to_csv(out/'sensibilidade_dados.csv',index=False)
    s=pd.read_csv(out/'resumo_anual.csv');assert len(s)==45;assert s.hours.nunique()==1;assert s.hours.iloc[0]==m['hours_integrated'];assert np.isfinite(s.select_dtypes('number')).all().all();assert (s.age_h>=0).all()
    # Robust fixed position at each tested peak: feasible for every load model, minimize worst-case ageing.
    robust=s.groupby(['peak_proxy_mva','tap']).agg(all_models_feasible=('feasible_normal','all'),worst_age_h=('age_h','max'),worst_hotspot_c=('hotspot_max_c','max'),lowest_v=('vmin','min'),highest_v=('vmax','max')).reset_index()
    robust.to_csv(out/'robustez_tape_fixo.csv',index=False)
    print('Regression checks passed; sensitivity and robust fixed-tap screening saved.')
if __name__=='__main__':main()
