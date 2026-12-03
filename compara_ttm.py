"""P7: compare V5 RK4 with Alliander TTM 0.7.0 in separate Python environments.
Run --export in the V5 environment and --compare in the TTM environment.
Uses the same K, ambient profiles and parameters. Outputs do not establish physical validation.
API: https://alliander-opensource.github.io/transformer-thermal-model/
"""
import argparse
from pathlib import Path
from importlib.metadata import version
import json
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'resultados_ttm'
INOM = 20e6 / (np.sqrt(3) * 13800)
WARM = 3
SPEC = dict(load_loss=90000, no_load_loss=15000, nom_load_sec_side=float(INOM),
            time_const_oil=150, top_oil_temp_rise=52, oil_const_k11=.5,
            winding_const_k21=2, winding_const_k22=2, oil_exp_x=.8,
            winding_exp_y=1.3, winding_oil_gradient=20, hot_spot_fac=1.3,
            time_const_windings=7, amb_temp_surcharge=0, end_temp_reduction=0)

def export(backend):
    from gemeo_trafo_sim import read_profiles, electrical, thermal
    d = read_profiles(ROOT / 'cenarios_24h.csv')
    cases = {}
    for c, g in d.groupby('cenario'):
        k = electrical(g, backend=backend)[:,4]
        a = g.ambiente_c.to_numpy()
        o, h, _, state = thermal(k, a, initial=cases['C1'][4] if c=='C2' else None, return_state=True)
        cases[c] = (k, a, o, h, state)
    OUT.mkdir(exist_ok=True)
    frames = []
    for c, (k,a,o,h,state) in cases.items():
        # The warm-up uses the normal day before C2, otherwise the same cyclic day.
        wk,wa,*_ = cases['C1' if c=='C2' else c]
        # C1 and C2 share their midnight value; reject a discontinuity before using periodic closure.
        if not np.allclose([wk[0],wa[0]],[k[0],a[0]]):
            raise ValueError('Warm-up boundary is discontinuous; review profile.')
        for step in (1,15):
            idx = np.arange(0, (WARM+1)*1440+1,step)
            knots = np.arange(0,(WARM+1)*1440+1,15)
            ki = np.interp(idx,knots,np.r_[np.tile(wk,WARM),k,k[0]])
            ai = np.interp(idx,knots,np.r_[np.tile(wa,WARM),a,a[0]])
            f = pd.DataFrame(dict(cenario=c, passo_min=step, minuto=idx, K=ki, ambiente_c=ai))
            f['oleo_rk4']=np.nan; f['hotspot_rk4']=np.nan
            sel = idx>WARM*1440; minute = idx[sel]-WARM*1440-1
            f.loc[sel,'oleo_rk4']=o[minute]; f.loc[sel,'hotspot_rk4']=h[minute]
            frames.append(f)
    pd.concat(frames,ignore_index=True).to_csv(OUT/'entrada_ttm.csv',index=False)
    (OUT/'proveniencia.json').write_text(json.dumps({'backend':backend,'spec':SPEC,'warmup_days':WARM,'intervals_min':[1,15],'method':'V5 RK4 linear interpolation; TTM native interval'},indent=2),encoding='utf-8')
    print('Entradas exportadas:',OUT/'entrada_ttm.csv')

def compare():
    from transformer_thermal_model.model import Model
    from transformer_thermal_model.cooler import CoolerType
    from transformer_thermal_model.schemas import UserTransformerSpecifications, InputProfile
    from transformer_thermal_model.transformer import PowerTransformer
    if version('transformer-thermal-model') != '0.7.0':
        raise RuntimeError('Use a versao 0.7.0 para reproducibilidade.')
    d = pd.read_csv(OUT/'entrada_ttm.csv')
    rows=[]; frames=[]
    def run(k,a,step):
        ti=pd.date_range('2025-01-01',periods=len(k),freq=f'{step}min')
        p=InputProfile.create(datetime_index=ti,load_profile=np.asarray(k)*INOM,ambient_temperature_profile=np.asarray(a))
        tr=PowerTransformer(user_specs=UserTransformerSpecifications(**SPEC),cooling_type=CoolerType.ONAF)
        r=Model(temperature_profile=p,transformer=tr).run()
        o=np.asarray(r.top_oil_temp_profile).reshape(-1);h=np.asarray(r.hot_spot_temp_profile).reshape(-1)
        if len(o)!=len(k) or len(h)!=len(k) or not np.isfinite(np.r_[o,h]).all():
            raise RuntimeError('Saida TTM invalida')
        return o,h
    o,h=run(np.ones(1441),np.full(1441,20.),1)
    print('Teste regime permanente: oleo',o[-1],'hotspot',h[-1], '(esperado 72 / 98 C)')
    if abs(o[-1]-72)>.05 or abs(h[-1]-98)>.05:
        raise RuntimeError('Teste estacionario falhou: conferir parametros e API antes de comparar.')
    steady_oil,steady_hot=float(o[-1]),float(h[-1])
    for (c,step),g in d.groupby(['cenario','passo_min']):
        o,h=run(g.K,g.ambiente_c,int(step))
        g=g.copy();g['oleo_ttm']=o;g['hotspot_ttm']=h
        g=g[g.minuto>WARM*1440].copy(); g['minuto_dia']=g.minuto-WARM*1440
        er=g.hotspot_ttm-g.hotspot_rk4; eo=g.oleo_ttm-g.oleo_rk4
        age=lambda x: float(np.exp(15000/383-15000/(x+273)).sum()*step/60)
        rows.append(dict(cenario=c,passo_min=step,hotspot_rk4_max=g.hotspot_rk4.max(),hotspot_ttm_max=g.hotspot_ttm.max(),delta_pico_c=g.hotspot_ttm.max()-g.hotspot_rk4.max(),erro_max_c=abs(er).max(),rmse_c=np.sqrt(np.mean(er**2)),erro_oleo_max_c=abs(eo).max(),age_rk4_h=age(g.hotspot_rk4),age_ttm_h=age(g.hotspot_ttm)))
        frames.append(g)
    df=pd.DataFrame(rows);df.to_csv(OUT/'comparacao_ttm.csv',index=False);pd.concat(frames).to_csv(OUT/'curvas_ttm.csv',index=False)
    p=OUT/'proveniencia.json';meta=json.loads(p.read_text(encoding='utf-8'));meta.update(ttm=version('transformer-thermal-model'),pandas=pd.__version__,numpy=np.__version__,stationary_oil=steady_oil,stationary_hotspot=steady_hot,stationary_test='passed (absolute tolerance 0.05 K)');p.write_text(json.dumps(meta,indent=2),encoding='utf-8')
    print(df.to_string(index=False));print('Saidas:',OUT)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);m=p.add_mutually_exclusive_group(required=True);m.add_argument('--export',action='store_true');m.add_argument('--compare',action='store_true');p.add_argument('--backend',choices=['numpy','pandapower'],default='pandapower');a=p.parse_args()
    export(a.backend) if a.export else compare()
