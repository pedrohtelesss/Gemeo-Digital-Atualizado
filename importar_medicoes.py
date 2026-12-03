"""Import official INMET and ONS files, construct a regional proxy, never TR-01 telemetry."""
import argparse, hashlib, json, io, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from gemeo_trafo_sim import ROOT, FP, electrical, thermal, simulate, summary, MODELS, TAPS
INMET='https://portal.inmet.gov.br/uploads/dadoshistoricos/2025.zip'
ONS='https://ons-aws-prod-opendata.s3.amazonaws.com/dataset/curva-carga-ho/CURVA_CARGA_2025.csv'
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def inmet(path):
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            members=[x for x in z.namelist() if 'A101' in x.upper() and 'MANAUS' in x.upper() and x.lower().endswith('.csv')]
            if len(members)!=1:raise ValueError(f'Esperado exatamente um CSV Manaus A101: {members}')
            raw=z.read(members[0])
    else:raw=Path(path).read_bytes()
    txt=raw.decode('latin-1');lines=txt.splitlines(); header=next(i for i,l in enumerate(lines) if 'HORA' in l.upper() and 'DATA' in l.upper() and ';' in l)
    if 'A101' not in '\n'.join(lines[:header]).upper():raise ValueError('INMET: estação A101 não confirmada nos metadados')
    d=pd.read_csv(io.StringIO('\n'.join(lines[header:])),sep=';',decimal=',');cols=d.columns
    t=next(c for c in cols if 'TEMPERATURA DO AR' in c.upper() and 'BULBO SECO' in c.upper())
    hours=d.iloc[:,1].astype(str).str.extract(r'(\d{1,4})')[0].str.zfill(4).str[:2]
    utc=pd.to_datetime(d.iloc[:,0].astype(str)+' '+hours+':00',errors='raise',format='mixed',utc=True)
    temp=pd.to_numeric(d[t].astype(str).str.replace(',','.',regex=False),errors='coerce').where(lambda x:x.between(-10,55))
    return pd.Series(temp.to_numpy(),index=pd.DatetimeIndex(utc).tz_convert('America/Manaus'),name='temp')
def ons(path,tz,ts_col,load_col,region_col,region):
    d=pd.read_csv(path,sep=';',encoding='utf-8-sig',decimal=',');d=d[d[region_col].astype(str).str.strip().str.upper()==region.upper()]
    if d.empty:raise ValueError('Região ONS não encontrada; confira as colunas e o identificador.')
    ts=pd.DatetimeIndex(pd.to_datetime(d[ts_col],errors='raise',format='mixed'))
    if ts.tz is None:ts=ts.tz_localize(tz,ambiguous='raise',nonexistent='raise')
    load=pd.to_numeric(d[load_col].astype(str).str.replace(',','.',regex=False),errors='coerce').where(lambda x:x>0)
    return pd.Series(load.to_numpy(),index=ts.tz_convert('America/Manaus'),name='load')
def make_profiles(temp,load,peak=20.):
    for s in (temp,load):
        if s.index.has_duplicates:raise ValueError('Datas duplicadas no arquivo de origem')
    joined=pd.concat([temp,load],axis=1).sort_index();days={}
    for date,g in joined.groupby(joined.index.date):
        if len(g)==24 and not g.isna().any().any() and list(g.index.hour)==list(range(24)):days[str(date)]=g
    if len(days)<2:raise ValueError('Menos de dois dias locais completos, sem lacunas e simultâneos.')
    stats=pd.DataFrame([dict(date=date,tmax=g.temp.max(),tmean=g.temp.mean()) for date,g in days.items()]);hot=stats.sort_values(['tmax','date'],ascending=[False,True]).iloc[0].date;median=stats.tmean.median();typ=stats[stats.date!=hot].assign(dist=lambda d:abs(d.tmean-median)).sort_values(['dist','date']).iloc[0].date
    # Same peak for both days isolates ambient and load-shape effects; this is a proxy.
    rows=[];t=np.arange(96)/4
    for c,day in [('C1',typ),('C2',typ),('C3',hot)]:
        g=days[day]; interp=lambda x:np.interp(t,np.arange(25),np.r_[x,x[0]])
        s=interp(g.load.to_numpy())/g.load.max()*peak
        if c=='C2':s+=7.5*np.clip(np.minimum((t-17)/.75,(21.5-t)/.75),0,1)
        rows.append(pd.DataFrame(dict(cenario=c,hora=t,p_mw=s*FP,q_mvar=s*np.sqrt(1-FP**2),ambiente_c=interp(g.temp.to_numpy()),date_local=day,source='INMET A101 + ONS North proxy'+(' + synthetic emergency' if c=='C2' else ''))))
    return pd.concat(rows,ignore_index=True),dict(complete_days=len(days),typical_date=typ,hot_date=hot,peak_proxy_mva=peak,local_zone='America/Manaus',selection='hottest hourly maximum; typical closest daily mean to median; daily periodic closure')
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--inmet',required=True);p.add_argument('--ons',required=True);p.add_argument('--ons-tz',required=True,help='Timezone confirmed in ONS documentation for naive timestamps');p.add_argument('--time-col',default='din_instante');p.add_argument('--load-col',default='val_cargaenergiahomw');p.add_argument('--region-col',default='id_subsistema');p.add_argument('--region',default='N');p.add_argument('--peak',type=float,default=20.);p.add_argument('--out',default=ROOT/'resultados_medidos');p.add_argument('--backend',choices=['numpy','pandapower'],default='numpy');a=p.parse_args()
    if not 0<a.peak<=30:raise ValueError('Pico nominal deve estar entre 0 e 30 MVA.')
    out=Path(a.out);out.mkdir(exist_ok=True,parents=True);d,m=make_profiles(inmet(a.inmet),ons(a.ons,a.ons_tz,a.time_col,a.load_col,a.region_col,a.region),a.peak);m.update(inmet_url=INMET,ons_url=ONS,inmet_sha256=sha(a.inmet),ons_sha256=sha(a.ons),ons_timezone=a.ons_tz,ons_region=a.region,classification='Measured weather + scaled regional demand proxy, not transformer measurements');d.to_csv(out/'perfis_proxy.csv',index=False);(out/'proveniencia.json').write_text(json.dumps(m,indent=2),encoding='utf-8')
    normal=d[d.cenario=='C1'];rows=[]
    for c,g in d.groupby('cenario'):
        for t in TAPS:
            for model in MODELS:rows.append(summary(simulate(g,t,model,backend=a.backend,normal=normal)))
    pd.DataFrame(rows).to_csv(out/'resumo_proxy.csv',index=False);print(json.dumps(m,indent=2))
if __name__=='__main__':main()
