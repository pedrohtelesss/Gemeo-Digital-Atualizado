"""Energy-aware seasonal screening. Conditional research, not operating approval."""
import argparse,itertools,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.signal import lfilter
from gemeo_trafo_sim import flow_numpy, fractions, Thermal, TAPS, MODELS, FP, R, faa
ROOT=Path(__file__).resolve().parent
PAIRS=list(itertools.product(TAPS,repeat=2))
KEY=['peak_proxy_mva','tap_first','tap_second','switches']
def inputs(folder):
    d=pd.read_csv(folder/'dados_horarios_alinhados.csv');m=json.loads((folder/'proveniencia.json').read_text());t=pd.DatetimeIndex(pd.to_datetime(d.time_manaus,utc=True)).tz_convert('America/Manaus')
    assert np.all(np.diff(t.asi8)==3600*10**9)
    split=int(np.flatnonzero(t==pd.Timestamp(f'{t[0].year}-08-01',tz='America/Manaus'))[0]);return d,m,t,split

def terms(K,amb,par,step):
    n=120//step;x=np.arange((len(K)-1)*n+1)/n;k=np.interp(x,np.arange(len(K)),K);ta=np.interp(x,np.arange(len(K)),amb)
    g=par.gradient*par.H_factor*k**par.y;u=[ta+par.oil*((1+R*k*k)/(1+R))**par.x,par.k21*g,(par.k21-1)*g]
    A=[];B=[];initial=[]
    for z,tau in zip(u,[par.k11*par.tau_o,par.k21*par.tau_w,par.tau_o/par.k22]):
        a=step/tau;A.append(1-a+a*a/2-a**3/6+a**4/24);initial.append(z[0]);g0,gm,g1=z[:-1:2],z[1::2],z[2::2];k1=a*g0;k2=a*(gm-k1/2);k3=a*(gm-k2/2);k4=a*(g1-k3);B.append((k1+2*k2+2*k3+k4)/6)
    return np.array(A),np.array(B),np.array(initial)

def integrate(x):return float(np.sum((x[:-1]+x[1:])/2))

def evaluate(s,amb,split,pf,model,par,step,pairs):
    p=s*pf;q=s*np.sqrt(1-pf**2);a,i,z=fractions(model)
    e={t:flow_numpy(p,q,t,model,details=True) for t in TAPS};f={t:terms(e[t][:,4],amb,par,step) for t in TAPS}
    real={t:p*(.15*(a+i*v[:,2]+z*v[:,2]**2)+.85*(a+i*v[:,3]+z*v[:,3]**2)) for t,v in e.items()}
    ref=integrate(real[0]);cut=split*(60//step);rows=[]
    for ta,tb in pairs:
        A,B,initial=f[ta];b=f[tb][1]
        forcing=np.concatenate([B[:,:cut],b[:,cut:]],axis=1)
        y=np.stack([lfilter([1],[1,-a0],v,zi=[a0*s0])[0] for a0,v,s0 in zip(A,forcing,initial)])
        hot=y[0]+y[1]-y[2];hmax=max(float(hot.max()),initial[0]+initial[1]-initial[2]);omax=max(float(y[0].max()),initial[0]);age=float(faa(hot,par.kraft).sum()*step/60)
        el=np.concatenate([e[ta][:split+1],e[tb][split:]]);vmin=el[:,2:4].min();vmax=el[:,2:4].max();K=el[:,4].max();hv,lv=el[:,7:9].max(axis=0)
        energy=integrate(real[ta][:split+1])+integrate(real[tb][split:]);loss=integrate(e[ta][:split+1,6])+integrate(e[tb][split:,6]);trloss=integrate(e[ta][:split+1,5])+integrate(e[tb][split:,5]);retention=energy/ref
        ok=bool(hmax<=120 and omax<=105 and vmin>=.93 and vmax<=1.05 and hv<=.5 and lv<=.4)
        rows.append(dict(tap_first=ta,tap_second=tb,switches=int(ta!=tb),hotspot_max_c=hmax,oil_max_c=omax,age_h=age,age_kraft_h=float(faa(hot,True).sum()*step/60),energy_mwh=energy,loss_mwh=loss,trafo_loss_mwh=trloss,age_per_mwh=age/energy,energy_vs_neutral=retention,vmin=vmin,vmax=vmax,Kmax=K,hv_line_ka=hv,lv_circuit_ka=lv,screen=ok,strict=bool(ok and K<=1),screen_energy=bool(ok and retention>=.99),strict_energy=bool(ok and retention>=.99 and K<=1),outage_1h_mwh=float(real[tb][split]) if ta!=tb else 0.))
    return rows

def deterministic(d,m,split,peaks,pairs=PAIRS,step=1):
    rows=[];amb=d.temp_used_c.to_numpy()
    for peak in peaks:
        s=d.regional_mw.to_numpy()/m['ons_reference_peak_mw']*peak
        for model in MODELS:
            for r in evaluate(s,amb,split,FP,model,Thermal(),step,pairs):rows.append(dict(peak_proxy_mva=peak,model=model,**r))
        print('Deterministic',peak,'step',step,flush=True)
    return pd.DataFrame(rows)

def best_det(df):
    g=df.groupby(KEY).agg(screen=('screen','all'),strict=('strict','all'),screen_energy=('screen_energy','all'),strict_energy=('strict_energy','all'),worst_age_h=('age_h','max'),worst_age_per_mwh=('age_per_mwh','max'),min_retention=('energy_vs_neutral','min'),max_loss_mwh=('loss_mwh','max'),worst_K=('Kmax','max')).reset_index();best=[]
    for crit in ['screen','strict','screen_energy','strict_energy']:
        for peak,z in g.groupby('peak_proxy_mva'):
            for policy,sub in [('fixed',z[z.switches==0]),('seasonal',z)]:
                sub=sub[sub[crit]].sort_values(['worst_age_per_mwh','switches','tap_first','tap_second']);best.append(dict(criterion=crit,policy=policy,**(sub.iloc[0].to_dict() if len(sub) else dict(peak_proxy_mva=peak))))
    return g,pd.DataFrame(best)

def mc(d,m,split,n,step,peaks):
    rng=np.random.default_rng(20261203);w=rng.dirichlet([1.,1.,1.],n);pf=rng.uniform(.90,1.,n);oil=rng.uniform(46.8,57.2,n);g=rng.uniform(18,22,n);H=rng.uniform(1.17,1.43,n);k21=rng.choice([2.,3.],n)
    amb=d.temp_used_c.to_numpy();rows=[];samples=pd.DataFrame(dict(draw=np.arange(n),p=w[:,0],i=w[:,1],z=w[:,2],pf=pf,oil=oil,gradient=g,H=H,k21=k21))
    for j in range(n):
        par=Thermal(oil=oil[j],gradient=g[j],H_factor=H[j],k21=k21[j]);
        for peak in peaks:
            s=d.regional_mw.to_numpy()/m['ons_reference_peak_mw']*peak
            for r in evaluate(s,amb,split,pf[j],w[j],par,step,PAIRS):rows.append(dict(draw=j,peak_proxy_mva=peak,**r))
        if (j+1)%8==0:print(f'Monte Carlo {j+1}/{n}',flush=True)
    return pd.DataFrame(rows),samples

def rank_mc(df):
    g=df.groupby(KEY).agg(n=('draw','size'),pass_fraction=('screen_energy','mean'),strict_fraction=('strict_energy','mean'),p95_age_per_mwh=('age_per_mwh',lambda x:x.quantile(.95)),mean_age_h=('age_h','mean'),p95_age_h=('age_h',lambda x:x.quantile(.95)),p95_kraft_age_h=('age_kraft_h',lambda x:x.quantile(.95)),min_retention=('energy_vs_neutral','min')).reset_index();g['wilson_low']=(g.pass_fraction+1.96**2/(2*g.n)-1.96*np.sqrt(g.pass_fraction*(1-g.pass_fraction)/g.n+1.96**2/(4*g.n**2)))/(1+1.96**2/g.n)
    return g.sort_values(['peak_proxy_mva','p95_age_per_mwh','switches'])

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,default=ROOT/'resultados_historicos');p.add_argument('--out',type=Path,default=ROOT/'resultados_v7');p.add_argument('--samples',type=int,default=256);p.add_argument('--step',type=int,choices=[1,2,3,5],default=5);p.add_argument('--skip-mc',action='store_true');p.add_argument('--locked',type=Path,help='Evaluate preselected policies, no reselection');args=p.parse_args();args.out.mkdir(exist_ok=True,parents=True);d,m,t,split=inputs(args.input)
    if args.locked:
        locked=pd.read_csv(args.locked).dropna(subset=['tap_first','tap_second']);frames=[]
        for peak,g in locked.groupby('peak_proxy_mva'):
            pairs=sorted(set(zip(g.tap_first.astype(int),g.tap_second.astype(int))));frames.append(deterministic(d,m,split,[peak],pairs))
        pd.concat(frames).to_csv(args.out/'locked_evaluation.csv',index=False);return
    det=deterministic(d,m,split,[17,20,24]);det.to_csv(args.out/'deterministico.csv',index=False);g,b=best_det(det);g.to_csv(args.out/'robustos.csv',index=False);b.to_csv(args.out/'melhores.csv',index=False)
    chk=det[det.peak_proxy_mva==20].merge(deterministic(d,m,split,[20],step=args.step),on=['peak_proxy_mva','model','tap_first','tap_second'],suffixes=('_1min','_coarse'));chk['delta_hotspot_abs']=(chk.hotspot_max_c_1min-chk.hotspot_max_c_coarse).abs();chk['age_rel_pct']=100*(chk.age_h_1min-chk.age_h_coarse).abs()/chk.age_h_1min;chk.to_csv(args.out/'validacao_passo.csv',index=False)
    if not args.skip_mc:
        draws,samples=mc(d,m,split,args.samples,args.step,[17,20]);draws.to_csv(args.out/'mc_amostras.csv',index=False);samples.to_csv(args.out/'mc_parametros.csv',index=False);rank_mc(draws).to_csv(args.out/'mc_ranking.csv',index=False)
        conv=[]
        for n in sorted(set([min(32,args.samples),min(64,args.samples),min(128,args.samples),args.samples])):
            r=rank_mc(draws[draws.draw<n]);r['prefix_n']=n;conv.append(r)
        pd.concat(conv).to_csv(args.out/'mc_convergencia.csv',index=False)
        ranking=rank_mc(draws);chosen=[]
        for peak,g0 in ranking.groupby('peak_proxy_mva'):
            for rule in ['pass_fraction','strict_fraction']:
                for policy,sub in [('fixed',g0[g0.switches==0]),('seasonal',g0)]:
                    sub=sub[sub[rule]>=.95];chosen.append(dict(criterion=rule,policy=policy,**(sub.iloc[0].to_dict() if len(sub) else dict(peak_proxy_mva=peak))))
        picks=pd.DataFrame(chosen);picks.to_csv(args.out/'mc_melhores.csv',index=False)
        lock=pd.concat([b[['criterion','policy','peak_proxy_mva','tap_first','tap_second']],picks[['criterion','policy','peak_proxy_mva','tap_first','tap_second']]]).dropna(subset=['tap_first','tap_second']);lock.to_csv(args.out/'politicas_congeladas.csv',index=False)
    (args.out/'metodo.json').write_text(json.dumps(dict(year=int(t[0].year),hours=len(t)-1,change=str(t[split]),reference=m['ons_reference_peak_mw'],mc_step=args.step,mc_samples=0 if args.skip_mc else args.samples,seed=20261203,energy_floor='99% of neutral same-model energy (illustrative)',limits='LV buses 3 and 4 0.93–1.05; 120/105 C; assumed 0.50 kA HV line and 0.40 kA each LV circuit; optional K<=1; no accessory data',objective='minimize worst age per MWh; MC rank p95 with screen fractions, no calibrated probability',outage='illustrative one-hour interrupted energy, not simulated thermal outage or actual schedule',mc='uniform PF 0.90–1.00, symmetric Dirichlet ZIP, independent uniform oil/gradient/H and equiprobable k21; upgraded paper only; assumptions, no measured distributions'),indent=2),encoding='utf8')
    print(b.to_string(index=False))
if __name__=='__main__':main()
