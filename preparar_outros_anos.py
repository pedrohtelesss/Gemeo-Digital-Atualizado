"""Align new-year sources and test locked 2025 policies without re-optimization."""
import argparse,json
from pathlib import Path
import pandas as pd
from estudo_anual import read_sources
from estudo_v7 import inputs,deterministic
ROOT=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--year',type=int,required=True);p.add_argument('--inmet',type=Path);p.add_argument('--ons',type=Path);p.add_argument('--ons-tz',default='America/Sao_Paulo');p.add_argument('--normalize',choices=['anchor2025','per-year'],default='anchor2025');p.add_argument('--locked',type=Path,default=ROOT/'resultados_v7/politicas_congeladas.csv');p.add_argument('--out',type=Path);args=p.parse_args()
    met=args.inmet or ROOT/'data'/f'{args.year}.zip';ons=args.ons or ROOT/'data'/f'CURVA_CARGA_{args.year}.csv';out=args.out or ROOT/f'resultados_teste_{args.year}_{args.normalize}';out.mkdir(parents=True,exist_ok=True)
    d,m=read_sources(met,ons,args.ons_tz,args.year);m['ons_year_peak_mw']=m['ons_reference_peak_mw'];m['normalize']=args.normalize
    if args.normalize=='anchor2025':m['ons_reference_peak_mw']=json.loads((ROOT/'resultados_historicos/proveniencia.json').read_text())['ons_reference_peak_mw']
    d.to_csv(out/'dados_horarios_alinhados.csv');(out/'proveniencia.json').write_text(json.dumps(m,indent=2),encoding='utf8')
    d,m,_,split=inputs(out);locked=pd.read_csv(args.locked).dropna(subset=['tap_first','tap_second']);frames=[]
    for peak,g in locked.groupby('peak_proxy_mva'):
        pairs=sorted(set(zip(g.tap_first.astype(int),g.tap_second.astype(int))));frames.append(deterministic(d,m,split,[peak],pairs))
    result=pd.concat(frames,ignore_index=True);result.to_csv(out/'locked_evaluation.csv',index=False);print(result.to_string(index=False));print('No policy was reselected on the test year.')
if __name__=='__main__':main()
