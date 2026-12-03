"""Independent Monte Carlo confirmation for V8. Copy to V8 project root."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
import argparse,json,hashlib,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import binom,norm
import estudo_v7 as v7
from gemeo_trafo_sim import Thermal
ROOT=Path(__file__).resolve().parent
POL={17:{'fixed':(-2,-2),'seasonal':(-2,-1),'reverse':(-1,-2),'alternative':(0,-2)},20:{'fixed':(-2,-2),'seasonal':(-1,-2),'reverse':(-2,-1),'alternative':(0,-2)}}
DATA=None

def init_worker(folder):
    global DATA
    d,m,t,split=v7.inputs(Path(folder));DATA=(d.regional_mw.to_numpy()/m['ons_reference_peak_mw'],d.temp_used_c.to_numpy(),split)
    v7.TAPS=(-2,-1,0)

def eval_draw(task):
    j,p,i,z,pf,oil,g,H,k21=task
    load,amb,split=DATA;par=Thermal(oil=oil,gradient=g,H_factor=H,k21=k21);out=[]
    for peak,pol in POL.items():
        for label,r in zip(pol,v7.evaluate(load*peak,amb,split,pf,(p,i,z),par,5,list(pol.values()))):
            out.append(dict(draw=int(j),peak_proxy_mva=peak,policy=label,**r))
    return out

def samples(n,seed):
    # Fixed consumption per row preserves prefixes as n increases.
    u=np.random.default_rng(seed).random((n,8));e=-np.log1p(-u[:,:3]);w=e/e.sum(axis=1,keepdims=True)
    return pd.DataFrame(dict(draw=np.arange(n),p=w[:,0],i=w[:,1],z=w[:,2],pf=.90+.10*u[:,3],oil=46.8+10.4*u[:,4],gradient=18+4*u[:,5],H=1.17+.26*u[:,6],k21=np.where(u[:,7]<.5,2.,3.)))

def wilson(k,n):
    p=k/n;z=norm.ppf(.975);den=1+z*z/n;mid=(p+z*z/(2*n))/den;h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return max(0,mid-h),min(1,mid+h)

def quantile_ci(x,q=.95):
    x=np.sort(np.asarray(x));n=len(x);lo=int(binom.ppf(.025,n,q));hi=int(binom.ppf(.975,n,q))+1
    return (x[lo-1] if lo>=1 else -np.inf,x[hi-1] if hi<=n else np.inf)

def add_ref(df):
    ref=df[df.policy=='fixed'][['draw','peak_proxy_mva','energy_mwh']].rename(columns={'energy_mwh':'fixed_energy_mwh'})
    d=df.merge(ref,on=['draw','peak_proxy_mva'],validate='many_to_one');d['energy_vs_fixed']=d.energy_mwh/d.fixed_energy_mwh
    d['equiv99']=d.energy_vs_fixed>=.99;d['screen_equiv99']=d.screen & d.equiv99;d['strict_equiv99']=d.strict & d.equiv99
    d['age_kraft_per_mwh']=d.age_kraft_h/d.energy_mwh
    return d

def summaries(d):
    rows=[]
    for (peak,label),g in d.groupby(['peak_proxy_mva','policy']):
        r=dict(peak_proxy_mva=peak,policy=label,n=len(g));x=g.age_per_mwh.to_numpy();r.update(p95=np.quantile(x,.95),mean=np.mean(x),p95_low=quantile_ci(x)[0],p95_high=quantile_ci(x)[1],p95_kraft=np.quantile(g.age_kraft_per_mwh,.95),energy_ratio_p05=g.energy_vs_fixed.quantile(.05))
        for c in ['screen_energy','strict_energy','equiv99','screen_equiv99','strict_equiv99']:
            k=int(g[c].sum());lo,hi=wilson(k,len(g));r.update({c:k/len(g),c+'_low':lo,c+'_high':hi})
        rows.append(r)
    return pd.DataFrame(rows)

def paired(d,B=4000):
    rows=[];rng=np.random.default_rng(80925)
    for peak,g in d.groupby('peak_proxy_mva'):
        for metric in ('age_per_mwh','age_kraft_per_mwh'):
            p=g.pivot(index='draw',columns='policy',values=metric);a=p.fixed.to_numpy();b=p.seasonal.to_numpy();n=len(a);q=lambda v:np.quantile(v,.95);delta=100*(1-q(b)/q(a));boot=[]
            for _ in range(0,B,100):
                ix=rng.integers(0,n,(min(100,B-len(boot)),n));boot.extend(100*(1-np.quantile(b[ix],.95,axis=1)/np.quantile(a[ix],.95,axis=1)))
            lo,hi=np.quantile(boot,[.025,.975]);rows.append(dict(peak_proxy_mva=peak,metric=metric,n=n,p95_fixed=q(a),p95_seasonal=q(b),reduction_pct=delta,bootstrap_low_pct=lo,bootstrap_high_pct=hi,paired_win_fraction=float((b<a).mean()),bootstrap_reps=B))
    return pd.DataFrame(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--samples',type=int,default=1024);p.add_argument('--workers',type=int,default=2);p.add_argument('--seed',type=int,default=2026120309);p.add_argument('--input',type=Path,default=ROOT/'resultados_historicos');p.add_argument('--out',type=Path,default=ROOT/'resultados_mc_consolidado');args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    s=samples(args.samples,args.seed);s.to_csv(args.out/'parametros.csv',index=False);rows=[];t0=time.monotonic()
    with ProcessPoolExecutor(max_workers=args.workers,initializer=init_worker,initargs=(args.input,)) as pool:
        for j,r in enumerate(pool.map(eval_draw,s.itertuples(index=False,name=None),chunksize=2),1):
            rows.extend(r)
            if j%64==0 or j==args.samples:
                pd.DataFrame(rows).to_csv(args.out/'checkpoint.csv',index=False)
            if j%64==0 or j==args.samples:print(f'Independent Monte Carlo {j}/{args.samples} | {time.monotonic()-t0:.1f} s',flush=True)
    d=add_ref(pd.DataFrame(rows));d.to_csv(args.out/'amostras.csv',index=False);su=summaries(d);su.to_csv(args.out/'resumo.csv',index=False)
    conv=[]
    for n in sorted(set([min(x,args.samples) for x in (64,128,256,512,1024)]+[args.samples])):
        conv.append(summaries(d[d.draw<n]))
    pd.concat(conv,ignore_index=True).to_csv(args.out/'convergencia.csv',index=False);paired(d).to_csv(args.out/'comparacao_pareada.csv',index=False)
    z=d.merge(s,on='draw',validate='many_to_one');groups={'k21=2':z.k21==2,'k21=3':z.k21==3,'PF<0.95':z.pf<.95,'PF>=0.95':z.pf>=.95,'P dominant':(z.p>=z.i)&(z.p>=z.z),'I dominant':(z.i>z.p)&(z.i>=z.z),'Z dominant':(z.z>z.p)&(z.z>z.i)};parts=[]
    for name,mask in groups.items():
        r=summaries(z[mask]);r['group']=name;parts.append(r)
    pd.concat(parts).to_csv(args.out/'sensibilidade_subgrupos.csv',index=False)
    meta=dict(n=args.samples,seed=args.seed,step_min=5,policies=POL,independent_of_v7=True,bootstrap_seed=80925,bootstrap_reps=4000,inputs_sha256=hashlib.sha256((args.input/'dados_horarios_alinhados.csv').read_bytes()).hexdigest(),distributions='same as V7; hypothetical; no empirical calibration',screen_energy_reference='neutral',equiv99_reference='fixed -2/-2 same draw and peak',limitations='four policies preselected; 2025 only; no global reranking; confidence intervals conditional on assumed input distributions; no physical risk estimates')
    (args.out/'metodo.json').write_text(json.dumps(meta,indent=2));print(su[['peak_proxy_mva','policy','n','p95','strict_energy','equiv99','strict_equiv99']].to_string(index=False));print(pd.read_csv(args.out/'comparacao_pareada.csv').to_string(index=False))
if __name__=='__main__':main()
