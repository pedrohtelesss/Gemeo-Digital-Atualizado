"""Independent numerical verification of the IEC-type equations, not a third-party standard implementation."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from gemeo_trafo_sim import ROOT, read_profiles, electrical, thermal

def reference(k, ambient, initial=None):
    ts=np.arange(97)*15.; k=np.r_[k,k[0]]; ambient=np.r_[ambient,ambient[0]]
    def rhs(t,y):
        K=np.interp(t,ts,k); T=np.interp(t,ts,ambient)
        return [(T+52*((1+6*K*K)/7)**.8-y[0])/75,
                (52*K**1.3-y[1])/14,(26*K**1.3-y[2])/75]
    def integrate(y):
        r=solve_ivp(rhs,(0,1440),y,method='DOP853',rtol=1e-10,atol=1e-11,max_step=2,t_eval=np.arange(1,1441))
        if not r.success: raise RuntimeError(r.message)
        return r.y
    if initial is None:
        initial=np.array([60.,30.,15.])
        for _ in range(20):
            y=integrate(initial); end=y[:,-1]
            if np.max(abs(end-initial))<1e-8: break
            initial=end
        else: raise RuntimeError('Periodic state not reached')
    y=integrate(initial); return y[0],y[0]+y[1]-y[2],y[:,-1]

def run(out=ROOT/'resultados'):
    out=Path(out);out.mkdir(exist_ok=True,parents=True);d=read_profiles(ROOT/'cenarios_24h.csv'); rows=[]
    for c,g in d.groupby('cenario'):
        k=electrical(g)[:,4]; a=g.ambiente_c.to_numpy()
        o,h,_,s=thermal(k,a,initial=base_rk if c=='C2' else None,return_state=True)
        ro,rh,rs=reference(k,a,base_ref if c=='C2' else None)
        if c=='C1': base_rk,base_ref=s,rs
        rows.append(dict(cenario=c,hotspot_rk4=h.max(),hotspot_dop853=rh.max(),max_abs_hotspot_c=np.max(abs(h-rh)),max_abs_oil_c=np.max(abs(o-ro)),age_rk4_h=np.exp(15000/383-15000/(h+273)).sum()/60,age_dop853_h=np.exp(15000/383-15000/(rh+273)).sum()/60))
    res=pd.DataFrame(rows);res.to_csv(out/'validacao_termica_independente.csv',index=False);print(res.to_string(index=False));assert res.max_abs_hotspot_c.max()<.002
if __name__=='__main__':run()
