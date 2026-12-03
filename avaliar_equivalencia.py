"""Compare every seasonal pair to the selected fixed policy's energy in each model."""
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parent

def main():
    out=ROOT/'resultados_v7';d=pd.read_csv(out/'deterministico.csv');b=pd.read_csv(out/'melhores.csv');rows=[];details=[]
    for peak in [17,20]:
        fix=b[(b.criterion=='screen_energy')&(b.policy=='fixed')&(b.peak_proxy_mva==peak)].iloc[0];tap=int(fix.tap_first)
        a=d[d.peak_proxy_mva==peak];ref=a[(a.tap_first==tap)&(a.tap_second==tap)][['model','energy_mwh','age_h','age_per_mwh']].rename(columns=lambda c:c if c=='model' else c+'_fixed');j=a.merge(ref,on='model',validate='many_to_one');j['energy_vs_fixed']=j.energy_mwh/j.energy_mwh_fixed;j['age_ratio_fixed']=j.age_h/j.age_h_fixed;j['normalized_ratio_fixed']=j.age_per_mwh/j.age_per_mwh_fixed;details.append(j)
        for floor in [0.97,0.99,1.0]:
            for strict in [False,True]:
                j['eligible']=j['strict' if strict else 'screen']&(j.energy_vs_fixed>=floor-1e-12);g=j.groupby(['tap_first','tap_second','switches']).agg(all_pass=('eligible','all'),worst_age_per_mwh=('age_per_mwh','max'),worst_age_h=('age_h','max'),minimum_energy_ratio=('energy_vs_fixed','min')).reset_index();g=g[g.all_pass].sort_values(['worst_age_per_mwh','switches','tap_first','tap_second']);rows.append(dict(peak_proxy_mva=peak,floor=floor,strict_K=strict,**(g.iloc[0].to_dict() if len(g) else {})))
    pd.concat(details).to_csv(out/'energia_vs_fixo.csv',index=False);pd.DataFrame(rows).to_csv(out/'sensibilidade_piso_energia.csv',index=False);print(pd.DataFrame(rows).to_string(index=False))
if __name__=='__main__':main()
