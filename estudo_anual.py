"""Historical weather and scaled regional-load experiment, not TR-01 telemetry.
Place beside gemeo_trafo_sim.py (V5) and run with Python >=3.10.
"""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.signal import lfilter
from gemeo_trafo_sim import flow_numpy, flow_pp, FP, TAPS, MODELS, faa, Thermal, R

def read_sources(met, ons, tz, year=2025, max_gap_h=6):
    with zipfile.ZipFile(met) as z:
        names=[n for n in z.namelist() if 'A101_MANAUS' in n.upper() and n.upper().endswith('.CSV')]
        if len(names)!=1: raise ValueError('Expected one Manaus A101 CSV')
        raw=z.read(names[0]); station=names[0]
    d=pd.read_csv(io.BytesIO(raw),sep=';',encoding='latin1',skiprows=8,decimal=',')
    col=next(c for c in d if 'BULBO SECO' in c.upper())
    idx=pd.DatetimeIndex(pd.to_datetime(d.iloc[:,0].astype(str)+' '+d.iloc[:,1].str[:2]+':00',utc=True)).tz_convert('America/Manaus')
    temp=pd.Series(pd.to_numeric(d[col],errors='coerce').where(lambda x:x.between(-10,55)).to_numpy(),index=idx,name='temp_observed_c')
    o=pd.read_csv(ons,sep=';'); o=o[o.id_subsistema=='N']; idx=pd.DatetimeIndex(pd.to_datetime(o.din_instante)).tz_localize(tz).tz_convert('America/Manaus')
    load=pd.Series(pd.to_numeric(o.val_cargaenergiahomwmed,errors='raise').to_numpy(),index=idx,name='regional_mw')
    if temp.index.has_duplicates or load.index.has_duplicates:raise ValueError('Duplicate timestamps')
    if load.isna().any() or (load<=0).any():raise ValueError('Invalid ONS data')
    start=max(temp.index.min(),load.index.min(),pd.Timestamp(f'{year}-01-01',tz='America/Manaus'))
    end=min(temp.index.max(),load.index.max(),pd.Timestamp(f'{year}-12-31 23:00',tz='America/Manaus'))
    grid=pd.date_range(start,end,freq='h'); a=pd.concat([temp,load],axis=1).reindex(grid)
    if a.regional_mw.isna().any():raise ValueError('Missing load in common window')
    missing=a.temp_observed_c.isna(); groups=missing.groupby((missing!=missing.shift()).cumsum()).sum(); maxgap=int(groups.max())
    if maxgap>max_gap_h or missing.iloc[0] or missing.iloc[-1]:raise ValueError(f"Temperature gap >{max_gap_h} h or missing edge; no extrapolation")
    a['temp_used_c']=a.temp_observed_c.interpolate(method='time',limit_area='inside'); a['temp_interpolated']=missing
    if a.temp_used_c.isna().any():raise ValueError('Unfilled gap')
    a.index.name='time_manaus'; ref=float(load.max())
    m=dict(station=station,ons_timezone_assumed=tz,common_start=str(start),common_end=str(end),hours_integrated=len(a)-1,temperature_missing_raw=int(temp.isna().sum()),temperature_interpolated_common=int(missing.sum()),largest_gap_h=maxgap,ons_reference_peak_mw=ref,raw_inmet_rows=len(temp),raw_ons_north_rows=len(load),observed_min=float(temp.min()),observed_mean=float(temp.mean()),observed_max=float(temp.max()),observed_max_time=str(temp.idxmax()),inmet_sha256=hashlib.sha256(Path(met).read_bytes()).hexdigest(),ons_sha256=hashlib.sha256(Path(ons).read_bytes()).hexdigest())
    return a,m

def continuous(K,ambient,par=Thermal()):
    # Minute RK4, forcing evaluated every half-minute. Initial equilibrium only at first observation;
    # no daily resets. Right-end samples for integration (consistent with V5).
    n=(len(K)-1)*120; x=np.arange(n+1)/120; grid=np.arange(len(K))
    k=np.interp(x,grid,K); ta=np.interp(x,grid,ambient)
    oil=ta+par.oil*((1+R*k*k)/(1+R))**par.x; g=par.gradient*par.H_factor*k**par.y
    def state(u,tau):
        a=1/tau; A=1-a+a*a/2-a**3/6+a**4/24; g0,gm,g1=u[:-1:2],u[1::2],u[2::2]; k1=a*g0;k2=a*(gm-k1/2);k3=a*(gm-k2/2);k4=a*(g1-k3)
        b=(k1+2*k2+2*k3+k4)/6
        y,_=lfilter([1],[1,-A],b,zi=[A*u[0]]);return y
    top=state(oil,par.k11*par.tau_o);hot=top+state(par.k21*g,par.k21*par.tau_w)-state((par.k21-1)*g,par.tau_o/par.k22)
    return top,hot

def eval_case(a,ref,peak,tap,model,backend='numpy',temp=None):
    s=a.regional_mw.to_numpy()/ref*peak
    e=(flow_pp if backend=='pandapower' else flow_numpy)(s*FP,s*np.sqrt(1-FP**2),tap,model)
    top,hot=continuous(e[:,4],a.temp_used_c.to_numpy() if temp is None else temp)
    # Group minute results into intervals ending at the next hour, attribute to interval start.
    h=hot.reshape(-1,60);o=top.reshape(-1,60); f=faa(h)
    # hourly electrical endpoints; report hours where either end violates voltage (conservative interval flag, not exact duration).
    v=e[:,3];lo=np.minimum(v[:-1],v[1:]);hi=np.maximum(v[:-1],v[1:]);k=np.maximum(e[:-1,4],e[1:,4]);
    hr=pd.DataFrame(dict(hotspot_max_c=h.max(1),oil_max_c=o.max(1),age_h=f.mean(1),above120_h=(h>120).sum(1)/60,above140_h=(h>140).sum(1)/60,above105oil_h=(o>105).sum(1)/60,vmin=lo,vmax=hi,Kmax=k,voltage_flag=((lo<.93)|(hi>1.05)).astype(int)),index=a.index[:-1]);
    def aggregate(g):return dict(hours=len(g),hotspot_max_c=g.hotspot_max_c.max(),oil_max_c=g.oil_max_c.max(),age_h=g.age_h.sum(),above120_h=g.above120_h.sum(),above140_h=g.above140_h.sum(),above105oil_h=g.above105oil_h.sum(),vmin=g.vmin.min(),vmax=g.vmax.max(),Kmax=g.Kmax.max(),voltage_flag_intervals=g.voltage_flag.sum())
    r=aggregate(hr);r.update(peak_proxy_mva=peak,tap=tap,model=model,backend=backend,feasible_normal=bool(r['hotspot_max_c']<=120 and r['oil_max_c']<=105 and r['vmin']>=.93 and r['vmax']<=1.05),age_pct_ref=r['age_h']/180000*100)
    monthly=[dict(month=str(m),peak_proxy_mva=peak,tap=tap,model=model,**aggregate(g)) for m,g in hr.groupby(hr.index.strftime('%Y-%m'))]
    daily=[dict(date=str(m),peak_proxy_mva=peak,tap=tap,model=model,**aggregate(g)) for m,g in hr.groupby(hr.index.strftime('%Y-%m-%d'))]
    return r,monthly,daily

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--inmet',default='data/2025.zip');p.add_argument('--ons',default='data/CURVA_CARGA_2025.csv');p.add_argument('--ons-tz',required=True);p.add_argument('--out',default='resultados_historicos');p.add_argument('--backend',choices=['numpy','pandapower'],default='numpy');p.add_argument('--peaks',nargs='+',type=float,default=[17,20,24]);a=p.parse_args();out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    data,meta=read_sources(a.inmet,a.ons,a.ons_tz);data.to_csv(out/'dados_horarios_alinhados.csv');meta.update(peak_proxy_mva=a.peaks,backend=a.backend,classification='Observed ambient + annual scaled ONS regional load proxy; no TR-01 telemetry',initialization='first-sample thermal steady state, continuous chronological propagation',voltage='hourly endpoint screening; no intra-hour measurements',temperature='linear interpolation, interior gaps <=6 h, no boundary extrapolation',load='scaled by maximum of all North ONS records in supplied file, fixed FP 0.95; linear interpolation of K between hours',normal_limits='120 C hotspot, 105 C oil, B4 0.93–1.05 pu')
    (out/'proveniencia.json').write_text(json.dumps(meta,indent=2),encoding='utf8'); rows=[];months=[];days=[]
    for peak in a.peaks:
        for tap in TAPS:
            for model in MODELS:
                r,m,d=eval_case(data,meta['ons_reference_peak_mw'],peak,tap,model,a.backend); rows.append(r);months.extend(m);days.extend(d)
        print(f'Completed peak {peak:g} MVA',flush=True)
    df=pd.DataFrame(rows);df.to_csv(out/'resumo_anual.csv',index=False);pd.DataFrame(months).to_csv(out/'resumo_mensal.csv',index=False);pd.DataFrame(days).to_csv(out/'resumo_diario.csv',index=False)
    # Highest tested feasible peak, then lowest age, per model. This is discrete screening, not continuous optimum.
    feasible=df[df.feasible_normal].sort_values(['model','peak_proxy_mva','age_h'],ascending=[True,False,True]);feasible.groupby('model').head(1).to_csv(out/'melhor_caso_viavel.csv',index=False)
    print(df[['peak_proxy_mva','tap','model','hotspot_max_c','age_h','vmin','vmax','feasible_normal']].to_string(index=False))
if __name__=='__main__':main()
