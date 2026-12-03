"""Retrospective two-season tap screening, not an operating instruction."""
import argparse,itertools,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.signal import lfilter
from gemeo_trafo_sim import flow_numpy,FP,TAPS,MODELS,Thermal,R,faa
KEY=['peak_proxy_mva','tap','model']
def compare(n,p,out):
    a=pd.read_csv(n/'resumo_anual.csv'); b=pd.read_csv(p/'resumo_anual.csv')
    assert (n/'dados_horarios_alinhados.csv').read_bytes()==(p/'dados_horarios_alinhados.csv').read_bytes()
    j=a.merge(b,on=KEY,suffixes=('_np','_pp'),validate='one_to_one');assert len(j)==len(a)==len(b)==45
    assert (j.feasible_normal_np==j.feasible_normal_pp).all()
    for k in ['hotspot_max_c','oil_max_c','age_h','vmin','vmax','Kmax']:
        j[k+'_abs_diff']=(j[k+'_np']-j[k+'_pp']).abs()
    j['age_rel_diff_pct']=100*j.age_h_abs_diff/j.age_h_np
    j.to_csv(out/'comparacao_anual.csv',index=False)
    return a

def forcing(K,ambient):
    par=Thermal();x=np.arange((len(K)-1)*120+1)/120;grid=np.arange(len(K));k=np.interp(x,grid,K);ta=np.interp(x,grid,ambient)
    g=par.gradient*par.H_factor*k**par.y
    targets=[ta+par.oil*((1+R*k*k)/(1+R))**par.x,par.k21*g,(par.k21-1)*g]
    A=[];B=[];s=[]
    for u,tau in zip(targets,[par.k11*par.tau_o,par.k21*par.tau_w,par.tau_o/par.k22]):
        a=1/tau; A.append(1-a+a*a/2-a**3/6+a**4/24);s.append(u[0]);g0,gm,g1=u[:-1:2],u[1::2],u[2::2];k1=a*g0;k2=a*(gm-k1/2);k3=a*(gm-k2/2);k4=a*(g1-k3);B.append((k1+2*k2+2*k3+k4)/6)
    return np.array(A),np.array(B),np.array(s)

def evaluate(a,b,A,split,ea,eb,sa):
    # Thermal state remains continuous; electrical forcing uses the tap on each side.
    f=np.concatenate([a[:,:split*60],b[:,split*60:]],axis=1)
    y=np.stack([lfilter([1],[1,-q],u,zi=[q*s])[0] for q,u,s in zip(A,f,sa)])
    top=y[0];hot=top+y[1]-y[2];e=np.concatenate([ea[:split+1],eb[split:]])
    vmin=e[:,3].min();vmax=e[:,3].max();K=e[:,4].max(); hm=hot.max();om=top.max(); age=faa(hot).sum()/60
    ok=bool(hm<=120 and om<=105 and vmin>=.93 and vmax<=1.05)
    return dict(hotspot_max_c=hm,oil_max_c=om,age_h=age,vmin=vmin,vmax=vmax,Kmax=K,feasible_normal=ok,feasible_K_le_1=bool(ok and K<=1),above120_h=(hot>120).sum()/60)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--numpy-dir',default='resultados_historicos');p.add_argument('--pp-dir',default='resultados_historicos_pp');p.add_argument('--out',default='resultados_sazonais');p.add_argument('--switch',default='2025-08-01');args=p.parse_args();n=Path(args.numpy_dir);pp=Path(args.pp_dir);out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    base=compare(n,pp,out);m=json.loads((n/'proveniencia.json').read_text()); d=pd.read_csv(n/'dados_horarios_alinhados.csv');dates=pd.to_datetime(d.time_manaus,utc=True).dt.tz_convert('America/Manaus');sw=pd.Timestamp(args.switch,tz='America/Manaus');split=int(np.flatnonzero(dates==sw)[0]);assert 0<split<len(d)-1
    rows=[];ambient=d.temp_used_c.to_numpy()
    for peak in [17,20,24]:
        s=d.regional_mw.to_numpy()/m['ons_reference_peak_mw']*peak
        for model in MODELS:
            e={t:flow_numpy(s*FP,s*np.sqrt(1-FP**2),t,model) for t in TAPS};f={t:forcing(e[t][:,4],ambient) for t in TAPS}
            for a,b in itertools.product(TAPS,repeat=2):
                A,B,initial=f[a];r=evaluate(B,f[b][1],A,split,e[a],e[b],initial)
                if a==b:
                    old=base[(base.peak_proxy_mva==peak)&(base.model==model)&(base.tap==a)].iloc[0]
                    for k in ['hotspot_max_c','oil_max_c','age_h','vmin','vmax','Kmax']:np.testing.assert_allclose(r[k],old[k],rtol=1e-8,atol=1e-7)
                    assert r['feasible_normal']==old.feasible_normal
                rows.append(dict(peak_proxy_mva=peak,model=model,tap_first=a,tap_second=b,switches=int(a!=b),**r))
        print(f'Completed seasonal {peak} MVA',flush=True)
    df=pd.DataFrame(rows);df.to_csv(out/'todos_planos.csv',index=False)
    robust=df.groupby(['peak_proxy_mva','tap_first','tap_second','switches']).agg(feasible_normal=('feasible_normal','all'),feasible_K_le_1=('feasible_K_le_1','all'),worst_age_h=('age_h','max'),worst_hotspot_c=('hotspot_max_c','max'),worst_K=('Kmax','max'),vmin=('vmin','min'),vmax=('vmax','max')).reset_index();robust.to_csv(out/'planos_robustos.csv',index=False)
    best=[]
    for constraint in ['feasible_normal','feasible_K_le_1']:
        for peak,g in robust.groupby('peak_proxy_mva'):
            for kind,z in [('fixed',g[g.switches==0]),('seasonal',g)]:
                z=z[z[constraint]].sort_values(['worst_age_h','switches','tap_first','tap_second']);
                if len(z):best.append(dict(criterion=constraint,policy=kind,**z.iloc[0].to_dict()))
                else:best.append(dict(criterion=constraint,policy=kind,peak_proxy_mva=peak,feasible_normal=False))
    pd.DataFrame(best).to_csv(out/'melhores_robustos.csv',index=False)
    bestm=[]
    for (peak,model),g in df.groupby(['peak_proxy_mva','model']):
        for kind,z in [('fixed',g[g.switches==0]),('seasonal',g)]:
            z=z[z.feasible_normal].sort_values(['age_h','switches','tap_first','tap_second']);
            if len(z):bestm.append(dict(policy=kind,**z.iloc[0].to_dict()))
    pd.DataFrame(bestm).to_csv(out/'melhores_por_modelo.csv',index=False)
    (out/'metodo.json').write_text(json.dumps(dict(switch=str(sw),candidate_pairs=25,models=list(MODELS),peaks=[17,20,24],total=len(df),screen='B4 0.93–1.05 pu, hot spot <=120 C, oil <=105 C; optional K<=1; no outage duration or other asset limits',objective='minimize maximum annual equivalent aging over three models; fixed model over year',initial='equilibrium at first sample; continuous thermal state across switch; instantaneous electrical change; no outage transient',interpretation='retrospective exploratory screening, no measured TR-01 current or temperature'),indent=2),encoding='utf8')
    print(pd.DataFrame(best).to_string(index=False))
if __name__=='__main__':main()
