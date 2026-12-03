"""Modelo digital térmico TR-01: reconstrução do AP2 a partir dos anexos A–C."""
from pathlib import Path
from dataclasses import dataclass
from functools import lru_cache
import argparse
import numpy as np
import pandas as pd
from scipy.signal import lfilter
ROOT=Path(__file__).resolve().parent
TAPS=range(-2,3); MODELS=('PQ','Z','ZIP'); R=6.; VMIN=.93; VMAX=1.05; FP=.95
class FlowError(RuntimeError): pass
@dataclass(frozen=True)
class Thermal:
    oil:float=52.; gradient:float=26.; H_factor:float=1.; tau_o:float=150.; tau_w:float=7.
    x:float=.8; y:float=1.3; k11:float=.5; k21:float=2.; k22:float=2.; kraft:bool=False

def create_profiles():
    h=pd.read_csv(ROOT/'data/tabela_C1_horaria.csv'); t=np.arange(96)/4
    def interp(col):
        v=h[col].to_numpy();return np.interp(t,np.arange(25),np.r_[v,v[0]])
    # Anexo C: 7,5 MVA, 17h–21h30, rampas de 45 min.
    block=7.5*np.clip(np.minimum((t-17)/.75,(21.5-t)/.75),0,1)
    s1=interp('S_C1_mva');frames=[]
    for c,s,a in [('C1',s1,interp('Ta_C1_C2_c')),('C2',s1+block,interp('Ta_C1_C2_c')),('C3',interp('S_C3_mva'),interp('Ta_C3_c'))]:
        frames.append(pd.DataFrame(dict(cenario=c,hora=t,S_mva=s,p_mw=s*FP,q_mvar=s*np.sqrt(1-FP**2),ambiente_c=a)))
    return pd.concat(frames,ignore_index=True)

def read_profiles(path):
    d=pd.read_csv(path);cols=['cenario','hora','p_mw','q_mvar','ambiente_c']
    if not set(cols)<=set(d) or set(d.cenario)!={'C1','C2','C3'}:raise ValueError('CSV deve conter C1, C2 e C3; consulte o README.')
    for c,g in d.groupby('cenario'):
        if len(g)!=96 or not np.allclose(g.hora,np.arange(96)/4) or not np.isfinite(g[cols[1:]].to_numpy()).all() or (g.p_mw<0).any():raise ValueError(f'Perfil inválido: {c}')
    return d[cols].copy()

def fractions(model):
    if isinstance(model,str):return {'PQ':(1.,0.,0.),'Z':(0.,0.,1.),'ZIP':(.5,0.,.5)}[model]
    a,b,c=map(float,model)
    if min(a,b,c)<0 or not np.isclose(a+b+c,1):raise ValueError('Invalid ZIP fractions')
    return a,b,c

def monta_rede(tap=0,model='PQ'):
    import pandapower as pp
    if tap not in TAPS:raise ValueError('Tape inválido')
    n=pp.create_empty_network(sn_mva=100,f_hz=60,name='TR-01 AP2');b=[pp.create_bus(n,vn_kv=v,name=f'Barra {i+1}') for i,v in enumerate([138.,138.,13.8,13.8])]
    pp.create_ext_grid(n,b[0],vm_pu=1.)
    pp.create_line_from_parameters(n,b[0],b[1],15.,.12,.42,9.,.50,name='LT 138 kV')
    pp.create_transformer_from_parameters(n,b[1],b[2],sn_mva=20.,vn_hv_kv=138.,vn_lv_kv=13.8,vk_percent=9.,vkr_percent=.45,pfe_kw=15.,i0_percent=.35,shift_degree=30.,tap_side='hv',tap_neutral=0,tap_min=-2,tap_max=2,tap_step_percent=2.5,tap_pos=tap,tap_changer_type='Ratio',oltc=False,name='TR-01')
    pp.create_line_from_parameters(n,b[2],b[3],1.2,.25,.35,11.,.40,parallel=3,name='Alimentadores 13,8 kV')
    _,i,z=fractions(model)
    for bus in b[2:]:pp.create_load(n,bus,0.,0.,const_z_p_percent=100*z,const_z_q_percent=100*z,const_i_p_percent=100*i,const_i_q_percent=100*i)
    return n

def flow_pp(p,q,tap,model):
    import pandapower as pp
    n=monta_rede(tap,model);out=[]
    for idx,(pi,qi) in enumerate(zip(p,q)):
        n.load['p_mw']=[pi*.15,pi*.85];n.load['q_mvar']=[qi*.15,qi*.85]
        for alg,init in [('nr','results' if idx else 'flat'),('nr','flat'),('iwamoto_nr','flat')]:
            try:
                pp.runpp(n,algorithm=alg,init=init,max_iteration=100,tolerance_mva=1e-9 if model=='PQ' else 1e-7,numba=False,trafo_model='t',trafo_loading='current',voltage_depend_loads=True,calculate_voltage_angles=True)
                break
            except pp.LoadflowNotConverged:continue
        else:raise FlowError(f'Pandapower sem convergência: ponto {idx}, S={np.hypot(pi,qi):.3f} MVA, CST={tap}, carga={model}. Nenhum resultado foi inventado.')
        tr=n.res_trafo.iloc[0];k=tr.i_lv_ka*np.sqrt(3)*13.8/20
        out.append([*n.res_bus.vm_pu.to_numpy(),k,tr.pl_mw,n.res_line.pl_mw.sum()+tr.pl_mw])
    return np.array(out)

def flow_numpy(p,q,tap,model,details=False):
    """Verificação independente: Ybus π, iteração de injeção de corrente, base 100 MVA."""
    if tap not in TAPS:raise ValueError('Tape inválido')
    p,q=np.broadcast_arrays(p,q);shape=p.shape;Y=np.zeros((4,4),complex);branches=[]
    def branch(i,j,z,b=0j,a=1):
        y=1/z;mat=np.array([[(y+b/2)/abs(a)**2,-y/np.conj(a)],[-y/a,y+b/2]]);Y[np.ix_([i,j],[i,j])]+=mat;branches.append((i,j,mat))
    for i,j,kv,l,r,x,c,n in [(0,1,138,15,.12,.42,9.,1),(2,3,13.8,1.2,.25,.35,11.,3)]:
        zb=kv**2/100;branch(i,j,l*(r+1j*x)/zb/n,1j*2*np.pi*60*c*1e-9*l*zb*n)
    z=(.45+1j*np.sqrt(9**2-.45**2))/20;g=.015/100;im=.0035*20/100
    branch(1,2,z,g-1j*np.sqrt(im**2-g**2),(1+.025*tap)*np.exp(1j*np.pi/6))
    s=np.stack([np.zeros(shape),(p+1j*q)*.15/100,(p+1j*q)*.85/100],axis=-1);a,b,c=fractions(model);inv=np.linalg.inv(Y[1:,1:]);vs=1.+0j;v=np.broadcast_to(-inv@Y[1:,0]*vs,s.shape).copy()
    for _ in range(200):
        m=np.abs(v)
        with np.errstate(divide='ignore',invalid='ignore',over='ignore'):inj=-np.conj(s*(a+b*m+c*m*m)/v);nxt=(inj-Y[1:,0]*vs)@inv.T
        if not np.isfinite(nxt).all():raise FlowError('Fluxo independente: solução não finita')
        if np.max(np.abs(nxt-v))<1e-11:v=nxt;break
        v=nxt
    else:raise FlowError(f'Fluxo independente não convergiu: CST {tap}, carga {model}, pico {np.hypot(p,q).max():.2f} MVA')
    V=np.concatenate([np.full((*shape,1),vs),v],axis=-1);losses=np.zeros(shape);currents=[]
    for i,j,mat in branches:
        vv=V[...,[i,j]];I=vv@mat.T;loss=np.real(np.sum(vv*np.conj(I),axis=-1))*100;losses+=loss
        if (i,j)==(1,2):K=np.abs(I[...,1])*5;tr_loss=loss
        if (i,j) in [(0,1),(2,3)]:
            kv,parallel=(138.,1) if i==0 else (13.8,3)
            currents.append(np.max(np.abs(I),axis=-1)*100/(np.sqrt(3)*kv*parallel))
    out=np.concatenate([np.abs(V),K[...,None],tr_loss[...,None],losses[...,None]],axis=-1)
    return np.concatenate([out,*[c[...,None] for c in currents]],axis=-1) if details else out

def electrical(d,tap=0,model='PQ',scale=1.,backend='numpy'):
    return (flow_pp if backend=='pandapower' else flow_numpy)(d.p_mw.to_numpy()*scale,d.q_mvar.to_numpy()*scale,tap,model)

def faa(hot,kraft=False):return np.where(kraft,2**((hot-98)/6),np.exp(15000/383-15000/(hot+273)))

def thermal(K,ambient,par=Thermal(),form='IEC',initial=None,return_state=False):
    """RK4 de 1 min; K e Ta interpolados; condição periódica exata do mapa diário RK4.
    C2 recebe estado terminal de C1. Vetoriza amostras de incerteza.
    """
    K=np.asarray(K);ambient=np.broadcast_to(ambient,K.shape)
    def inter(a):
        a=np.concatenate([a,a[...,:1]],axis=-1);f=np.arange(30)/30
        v=a[...,:-1,None]*(1-f)+a[...,1:,None]*f
        return np.concatenate([v.reshape(*a.shape[:-1],2880),a[...,-1,None]],axis=-1)
    k=inter(K);ta=inter(ambient);oil=ta+par.oil*((1+R*k*k)/(1+R))**par.x;grad=par.gradient*par.H_factor*k**par.y
    def state(target,tau,start):
        shape=target.shape[:-1];target=target.reshape(-1,2881);taus=np.broadcast_to(tau,(*shape,1)).reshape(-1);y=np.empty((len(target),1440));ends=np.empty(len(target)); starts=None if start is None else np.broadcast_to(start,shape).reshape(-1)
        for tv in np.unique(taus):
            ix=np.flatnonzero(taus==tv);g=target[ix];a=1/tv;A=1-a+a*a/2-a**3/6+a**4/24
            # RK4 para y'=(g-y)/tau: termos forçantes com y inicial zero.
            g0,gm,g1=g[:,:-1:2],g[:,1::2],g[:,2::2];k1=a*g0;k2=a*(gm-k1/2);k3=a*(gm-k2/2);k4=a*(g1-k3);b=(k1+2*k2+2*k3+k4)/6
            if starts is None:
                last=lfilter([1],[1,-A],b,axis=-1)[:,-1];s0=last/(1-A**1440)
            else:s0=starts[ix]
            yy,_=lfilter([1],[1,-A],b,axis=-1,zi=(A*s0)[:,None]);y[ix]=yy;ends[ix]=yy[:,-1]
        return y.reshape(*shape,1440),ends.reshape(shape)
    start=[None]*3 if initial is None else initial
    if form=='IEC':
        top,a=state(oil,par.k11*par.tau_o,start[0]);h1,b=state(par.k21*grad,par.k21*par.tau_w,start[1]);h2,c=state((par.k21-1)*grad,par.tau_o/par.k22,start[2]);hot=top+h1-h2
    elif form=='IEEE_simplificado':
        top,a=state(oil,par.tau_o,start[0]);h1,b=state(grad,par.tau_w,start[1]);c=np.zeros_like(b);hot=top+h1
    else:raise ValueError(form)
    result=(top,hot,faa(hot,par.kraft));return (*result,(a,b,c)) if return_state else result

def simulate(d,tap=0,model='PQ',scale=1.,backend='numpy',par=Thermal(),form='IEC',normal=None):
    e=electrical(d,tap,model,scale,backend);initial=None
    if d.cenario.iloc[0]=='C2':
        if normal is None:normal=create_profiles().query("cenario=='C1'")
        en=electrical(normal,tap,model,scale,backend);*_,initial=thermal(en[:,4],normal.ambiente_c.to_numpy(),par,form,return_state=True)
    top,hot,age=thermal(e[:,4],d.ambiente_c.to_numpy(),par,form,initial);r=d.copy();r[['v1_pu','v2_pu','v3_pu','v4_pu','K','perdas_mw','perdas_rede_total_mw']]=e;r['p_mw']*=scale;r['q_mvar']*=scale
    for name,val in [('oleo_c',top),('hotspot_c',hot),('FAA',age)]:
        a=val.reshape(96,15);r[name]=a[:,-1];r[name+'_max']=a.max(axis=1)
    r['FAA_medio']=age.reshape(96,15).mean(axis=1)
    for lim in [120,140]:r[f'horas_acima_{lim}']=(hot.reshape(96,15)>lim).sum(axis=1)/60
    a,b,c=fractions(model);v3,v4=r.v3_pu,r.v4_pu;f3=a+b*v3+c*v3**2;f4=a+b*v4+c*v4**2
    r['p_real_mw']=r.p_mw*(.15*f3+.85*f4);r['q_real_mvar']=r.q_mvar*(.15*f3+.85*f4)
    r['alarme']=np.select([(r.hotspot_c_max>140)|(r.oleo_c_max>115),(r.hotspot_c_max>120)|(r.oleo_c_max>105)|(r.v4_pu<VMIN)|(r.v4_pu>VMAX)|(r.K>1)],['CRITICO','ALERTA'],default='NORMAL');r['tap']=tap;r['modelo_carga']=model;r['modelo_termico']=form;r['backend']=backend
    return r

def summary(r):
    return dict(cenario=r.cenario.iloc[0],tap=r.tap.iloc[0],modelo_carga=r.modelo_carga.iloc[0],modelo_termico=r.modelo_termico.iloc[0],backend=r.backend.iloc[0],pico_nominal_mva=np.hypot(r.p_mw,r.q_mvar).max(),pico_real_mva=np.hypot(r.p_real_mw,r.q_real_mvar).max(),v4_min=r.v4_pu.min(),v4_max=r.v4_pu.max(),K_max=r.K.max(),oleo_max=r.oleo_c_max.max(),hotspot_max=r.hotspot_c_max.max(),faa_max=r.FAA_max.max(),FEQA=r.FAA_medio.mean(),envelhecimento_h=r.FAA_medio.sum()/4,perda_vida_pct=r.FAA_medio.sum()/4/180000*100,horas_acima_120=r.horas_acima_120.sum(),horas_acima_140=r.horas_acima_140.sum(),perdas_mwh=r.perdas_mw.sum()/4,perdas_rede_total_mwh=r.perdas_rede_total_mw.sum()/4)

PEAKS=np.arange(5.,35.01,.1)
@lru_cache(maxsize=64)
def capacity_inputs(c,tap,model,signature):
    # Assinatura inclui dados, evitando reutilização quando o perfil for trocado.
    p,q,ta=np.array(signature).reshape(3,96);peak=np.hypot(p,q).max();ks=[];valid=[]
    for pk in PEAKS:
        try:e=flow_numpy(p*pk/peak,q*pk/peak,tap,model)
        except FlowError:ks.append(np.full(96,np.nan));valid.append(False);continue
        ks.append(e[:,4]);valid.append(e[:,3].min()>=VMIN and e[:,3].max()<=VMAX)
    return np.array(ks),np.array(valid),ta

def capacity(d,tap,model,limit):
    sig=tuple(d[['p_mw','q_mvar','ambiente_c']].to_numpy().T.ravel());ks,valid,ta=capacity_inputs(d.cenario.iloc[0],tap,model,sig);top,h,_=thermal(ks,ta)
    feasible=valid&(h.max(axis=-1)<=limit)&(top.max(axis=-1)<=(105 if limit==120 else 115))
    thermal_only=(h.max(axis=-1)<=limit)&(top.max(axis=-1)<=(105 if limit==120 else 115))
    return (PEAKS[feasible][-1] if feasible.any() else np.nan,PEAKS[thermal_only][-1] if thermal_only.any() else np.nan,bool(feasible[-1]))

def monte_carlo(d,tap,n=300,seed=2026,normal=None):
    rng=np.random.default_rng(seed);col=lambda x:np.asarray(x)[:,None]
    # Hipóteses exploratórias independentes: gradiente médio 18–22 K; H 1,17–1,43. O produto define o gradiente de ponto quente.
    par=Thermal(oil=col(rng.uniform(46.8,57.2,n)),gradient=col(rng.uniform(18.,22.,n)),H_factor=col(rng.uniform(1.17,1.43,n)),k21=col(rng.choice([2.,3.],n)),kraft=col(rng.random(n)<.5));e=electrical(d,tap);initial=None
    if d.cenario.iloc[0]=='C2':
        if normal is None:normal=create_profiles().query("cenario=='C1'")
        en=electrical(normal,tap);*_,initial=thermal(np.broadcast_to(en[:,4],(n,96)),normal.ambiente_c.to_numpy(),par,return_state=True)
    _,h,age=thermal(np.broadcast_to(e[:,4],(n,96)),d.ambiente_c.to_numpy(),par,initial=initial);peak=np.full(n,np.nan)
    # Capacidade diária periódica é definida para C1/C3; C2 é evento, não curva periódica.
    if d.cenario.iloc[0]!='C2':
        sig=tuple(d[['p_mw','q_mvar','ambiente_c']].to_numpy().T.ravel());ks,valid,ta=capacity_inputs(d.cenario.iloc[0],tap,'PQ',sig)
        ids=np.flatnonzero(valid)
        if len(ids):
            lo=np.full(n,-1);hi=np.full(n,len(ids))
            while np.any(hi-lo>1):
                mid=(lo+hi)//2;idx=ids[np.clip(mid,0,len(ids)-1)]
                top,hs,_=thermal(ks[idx],ta,par);ok=(hs.max(axis=-1)<=140)&(top.max(axis=-1)<=115)
                active=hi-lo>1;lo=np.where(active&ok,mid,lo);hi=np.where(active&~ok,mid,hi)
            peak=np.where(lo>=0,PEAKS[ids[np.maximum(lo,0)]],np.nan)
    return pd.DataFrame(dict(cenario=d.cenario.iloc[0],tap=tap,amostra=np.arange(n),oleo_nominal=par.oil[:,0],gradiente_medio=par.gradient[:,0],gradiente_nominal=par.gradient[:,0]*par.H_factor[:,0],H=par.H_factor[:,0],k21=par.k21[:,0],kraft=par.kraft[:,0],hotspot_max=h.max(axis=-1),violacao_140=h.max(axis=-1)>140,envelhecimento_h=age.sum(axis=-1)/60,pico_admissivel_mva=peak,atingiu_teto_grade=np.isclose(peak,PEAKS[-1])))

def autotestes(backend):
    fn=flow_pp if backend=='pandapower' else flow_numpy
    p=np.array([17*FP]);q=np.array([17*np.sqrt(1-FP**2)])
    v={tap:float(fn(p,q,tap,'PQ')[0,3]) for tap in TAPS}
    if not all(v[t]>v[t+1] for t in range(-2,2)):raise RuntimeError(f'CST inerte: {v}')
    if not 2<(v[-1]/v[0]-1)*100<3.2:raise RuntimeError('Passo de CST inesperado')
    if backend=='pandapower' and str(monta_rede().trafo.tap_changer_type.iloc[0])!='Ratio':raise RuntimeError('CST sem Ratio')
    np.testing.assert_allclose(faa(110),1.)
    top,h,_=thermal(np.ones(96),np.full(96,20.));np.testing.assert_allclose(top,72.,atol=1e-9);np.testing.assert_allclose(h,98.,atol=1e-9)
    return v

def run(args):
    import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
    out=Path(args.out);out.mkdir(parents=True,exist_ok=True);profiles=read_profiles(args.profiles);ds={c:d for c,d in profiles.groupby('cenario')};normal=ds['C1'];results=[];caps=[];mc=[];sens=[];comparisons=[];errors=[]
    print('Teste CST:',autotestes(args.backend),flush=True)
    for c,d in ds.items():
        print(f'Simulando {c} ({args.backend})...',flush=True)
        for model in MODELS:
            for tap in TAPS:
                try:r=simulate(d,tap,model,backend=args.backend,normal=normal);results.append(r)
                except FlowError as exc:errors.append(dict(cenario=c,tap=tap,modelo_carga=model,erro=str(exc)));print(exc,flush=True);continue
                if c!='C2' and not args.quick:
                    for lim in [120,140]:
                        peak,only,edge=capacity(d,tap,model,lim);caps.append(dict(cenario=c,tap=tap,modelo_carga=model,limite_c=lim,pico_nominal_mva=peak,pico_apenas_termico_mva=only,atingiu_teto_grade=edge,backend='numpy'))
        for tap in [0,-1]:
            for form in ['IEC','IEEE_simplificado']:
                try:comparisons.append(summary(simulate(d,tap,backend=args.backend,form=form,normal=normal)))
                except FlowError:pass
            for k in [2.,3.]:
                for kraft in [False,True]:
                    try:v=summary(simulate(d,tap,backend=args.backend,par=Thermal(k21=k,kraft=kraft),normal=normal));v.update(k21=k,papel='kraft' if kraft else 'estabilizado');sens.append(v)
                    except FlowError:pass
            if not args.quick and args.samples>0:mc.append(monte_carlo(d,tap,args.samples,normal=normal))
        fig,ax=plt.subplots(2,1,figsize=(8,6),sharex=True)
        for r in results:
            if r.cenario.iloc[0]!=c or r.modelo_carga.iloc[0]!='PQ':continue
            ax[0].plot(r.hora+.25,r.hotspot_c,label=f'CST {r.tap.iloc[0]:+d}');ax[1].plot(r.hora,r.v4_pu)
        for lim in [120,140]:ax[0].axhline(lim,color='gray',ls='--',lw=.8)
        for lim in [VMIN,VMAX]:ax[1].axhline(lim,color='gray',ls='--',lw=.8)
        ax[0].set_ylabel('Ponto quente (°C)');ax[1].set_ylabel('Barra 4 (pu)');ax[1].set_xlabel('Hora');ax[0].legend(ncol=3,fontsize=8)
        for a in ax:a.grid(alpha=.2);a.set_xlim(0,24)
        fig.suptitle(f'{c} — reconstrução AP2 | carga PQ | {args.backend}');fig.tight_layout();fig.savefig(out/f'{c}_tapes.png',dpi=180);plt.close(fig)
    if not results:raise RuntimeError('Nenhum fluxo convergiu.')
    ss=pd.DataFrame([summary(r) for r in results]);pd.concat(results,ignore_index=True).to_csv(out/'series_15min.csv',index=False);ss.to_csv(out/'resumo_cenarios.csv',index=False);pd.DataFrame(comparisons).to_csv(out/'comparacao_termica.csv',index=False);pd.DataFrame(sens).to_csv(out/'sensibilidade.csv',index=False);pd.DataFrame(errors,columns=['cenario','tap','modelo_carga','erro']).to_csv(out/'falhas_convergencia.csv',index=False)
    ref=pd.DataFrame(dict(cenario=['C1','C2','C3'],hotspot_AP2=[97.2,141.5,120.9],oleo_AP2=[74.4,103.1,92.4],envelhecimento_AP2=[2.1,50.5,21.4],v4_AP2=[.953,.928,.943],K_AP2=[.890,1.317,1.058]))
    check=ss.query("tap==0 and modelo_carga=='PQ'")[['cenario','hotspot_max','oleo_max','envelhecimento_h','v4_min','K_max']].merge(ref,on='cenario');check['delta_hotspot_c']=check.hotspot_max-check.hotspot_AP2;check['backend']=args.backend;check.to_csv(out/'validacao_AP2.csv',index=False)
    if caps:
        cap=pd.DataFrame(caps);cap.to_csv(out/'capacidade.csv',index=False);cap.dropna(subset=['pico_nominal_mva']).sort_values(['pico_nominal_mva','tap'],ascending=[False,True]).groupby(['cenario','modelo_carga','limite_c'],as_index=False).first().to_csv(out/'tapes_sazonais.csv',index=False)
    if mc:
        m=pd.concat(mc,ignore_index=True);m['backend']='numpy';m.to_csv(out/'monte_carlo_amostras.csv',index=False);m.groupby(['cenario','tap']).agg(amostras=('amostra','size'),prob_violacao_140=('violacao_140','mean'),pico_p05=('pico_admissivel_mva',lambda x:x.quantile(.05)),pico_p50=('pico_admissivel_mva','median'),pico_p95=('pico_admissivel_mva',lambda x:x.quantile(.95))).reset_index().assign(backend='numpy').to_csv(out/'monte_carlo_resumo.csv',index=False)
    if args.backend=='pandapower':
        rows=[]
        for c,d in ds.items():
            try:a=electrical(d);b=electrical(d,backend='pandapower');rows.append(dict(cenario=c,max_delta_v_pu=np.max(abs(a[:,:4]-b[:,:4])),max_delta_K=np.max(abs(a[:,4]-b[:,4])),max_delta_perdas_mw=np.max(abs(a[:,5]-b[:,5]))))
            except FlowError:pass
        pd.DataFrame(rows).to_csv(out/'validacao_fluxo_independente.csv',index=False)
    print(f'Concluído: {out}; backend={args.backend}; {len(results)}/45 casos; {len(errors)} falhas.',flush=True);print(check.to_string(index=False))
    if errors:print('Confira falhas_convergencia.csv: casos sem solução foram omitidos, não substituídos.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--profiles',default=ROOT/'cenarios_24h.csv');p.add_argument('--out',default=None);p.add_argument('--backend',choices=['numpy','pandapower'],default='pandapower');p.add_argument('--samples',type=int,default=300);p.add_argument('--quick',action='store_true');args=p.parse_args();args.out=args.out or ROOT/('resultados_pp' if args.backend=='pandapower' else 'resultados');run(args)
