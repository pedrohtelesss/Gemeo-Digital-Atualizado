"""Copy into V8 root and run to reproduce the original-sample audit."""
from pathlib import Path
import pandas as pd
from consolidar_mc_anual import POL,add_ref,summaries,paired
ROOT=Path(__file__).resolve().parent
if __name__=='__main__':
    x=pd.read_csv(ROOT/'resultados_v7/mc_amostras.csv');ys=[]
    for peak,pol in POL.items():
        for label,(a,b) in pol.items():
            q=x[(x.peak_proxy_mva==peak)&(x.tap_first==a)&(x.tap_second==b)].copy();q['policy']=label;ys.append(q)
    d=add_ref(pd.concat(ys,ignore_index=True));out=ROOT/'resultados_mc_consolidado';out.mkdir(exist_ok=True);summaries(d).to_csv(out/'auditoria_256_original.csv',index=False);paired(d).to_csv(out/'comparacao_original_256.csv',index=False)
