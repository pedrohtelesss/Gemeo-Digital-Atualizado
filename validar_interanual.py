"""Locked 2025 policy evaluation on 2023–24 historical inputs. No policy selection on test years."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from estudo_anual import read_sources
from estudo_v7 import deterministic,inputs
ROOT=Path(__file__).resolve().parent
LOCK={17:[(-2,-2),(-2,-1)],20:[(-2,-2),(-1,-2)]}
def evaluate_locked(d,m,split):
    return pd.concat([deterministic(d,m,split,[p],pairs) for p,pairs in LOCK.items()],ignore_index=True)
def fill_diurnal(a):
    b=a.copy();s=b.temp_observed_c;missing=s.isna();grp=missing.groupby((missing!=missing.shift()).cumsum())
    for _,mask in grp:
        if not mask.iloc[0] or len(mask)<=6:continue
        for t in mask.index:
            candidates=[t+pd.Timedelta(days=j) for j in range(-7,8) if j]
            vals=s.reindex(candidates).dropna()
            if len(vals)<4:raise ValueError('Insufficient diurnal donors')
            b.loc[t,'temp_used_c']=vals.median()
    return b

def summary(res):
    rows=[]
    for peak,pairs in LOCK.items():
        d=res[res.peak_proxy_mva==peak];f=d[(d.tap_first==pairs[0][0])&(d.tap_second==pairs[0][1])].set_index('model');s=d[(d.tap_first==pairs[1][0])&(d.tap_second==pairs[1][1])].set_index('model'); ratio=s.energy_mwh/f.energy_mwh
        rows.append(dict(peak_proxy_mva=peak,fixed_age_h=f.age_h.max(),seasonal_age_h=s.age_h.max(),age_reduction_pct=100*(1-s.age_h.max()/f.age_h.max()),fixed_age_per_mwh=f.age_per_mwh.max(),seasonal_age_per_mwh=s.age_per_mwh.max(),norm_reduction_pct=100*(1-s.age_per_mwh.max()/f.age_per_mwh.max()),min_energy_ratio=ratio.min(),fixed_screen=bool(f.screen.all()),seasonal_screen=bool(s.screen.all()),fixed_strict=bool(f.strict.all()),seasonal_strict=bool(s.strict.all()),seasonal_equiv99=bool(s.screen.all() and (ratio>=.99-1e-12).all()),fixed_Kmax=f.Kmax.max(),seasonal_Kmax=s.Kmax.max(),fixed_hotspot=f.hotspot_max_c.max(),seasonal_hotspot=s.hotspot_max_c.max(),fixed_loss_mwh=f.loss_mwh.max(),seasonal_loss_mwh=s.loss_mwh.max()))
    return pd.DataFrame(rows)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--data',type=Path,default=ROOT/'data');p.add_argument('--out',type=Path,default=ROOT/'resultados_interanuais');args=p.parse_args();out=args.out;out.mkdir(parents=True,exist_ok=True)
    anchor=json.loads((ROOT/'resultados_historicos/proveniencia.json').read_text())['ons_reference_peak_mw'];summaries=[];details=[];quality=[]
    for year in (2023,2024,2025):
        if year==2025:
            d,m,t,split=inputs(ROOT/'resultados_historicos');d=d.set_index(t);d.index.name='time_manaus';base=d.copy();base=base.drop(columns=['time_manaus'],errors='ignore');meta=m.copy()
        else:
            ons=args.data/f'CURVA_CARGA_{year}.csv'
            if not ons.exists() and year==2023:ons=args.data/'CURVA_CARGA_2023(1).csv'
            base,meta=read_sources(args.data/f'{year}.zip',ons,'America/Sao_Paulo',year,max_gap_h=12 if year==2023 else 6)
        peak=meta['ons_reference_peak_mw'];meta['year']=year;meta['max_gap_allowed_h']=12 if year==2023 else 6;meta['temperature_fill']='linear interior; 2023 sensitivity replaces gaps >6 h by median observed same local hour within +/-7 days';meta['fixed_anchor_mw']=anchor;quality.append(meta)
        base.to_csv(out/f'dados_{year}.csv');(out/f'proveniencia_{year}.json').write_text(json.dumps(meta,indent=2),encoding='utf8')
        split=int(np.flatnonzero(base.index==pd.Timestamp(f'{year}-08-01',tz='America/Manaus'))[0])
        variants=[('anchor2025','linear',anchor,base)]
        if year!=2025:variants.append(('per-year','linear',peak,base))
        if year==2023:
            alternative=fill_diurnal(base);alternative.to_csv(out/'dados_2023_diurnal.csv');variants.append(('anchor2025','diurnal-long',anchor,alternative));variants.append(('per-year','diurnal-long',peak,alternative))
        for norm,fill,ref,df in variants:
            print(year,norm,fill,flush=True);res=evaluate_locked(df,dict(ons_reference_peak_mw=ref),split);res.insert(0,'year',year);res.insert(1,'normalization',norm);res.insert(2,'gap_method',fill);details.append(res);s=summary(res);s.insert(0,'year',year);s.insert(1,'normalization',norm);s.insert(2,'gap_method',fill);s['actual_proxy_peak_mva']=s.peak_proxy_mva*df.regional_mw.max()/ref;summaries.append(s)
    pd.DataFrame(quality).to_csv(out/'qualidade_dados.csv',index=False);pd.concat(details).to_csv(out/'politicas_por_modelo.csv',index=False);s=pd.concat(summaries,ignore_index=True);s.to_csv(out/'comparacao_interanual.csv',index=False);print(s.to_string(index=False))
if __name__=='__main__':main()
