"""Painel para simulação offline: streamlit run dashboard.py."""
import streamlit as st
import pandas as pd
import numpy as np
from gemeo_trafo_sim import ROOT, simulate, summary, Thermal, read_profiles
st.set_page_config(page_title='Modelo térmico TR-01',layout='wide')
st.title('TR-01 | Modelo digital térmico')
st.warning('Reconstrução do AP2 com os dados horários publicados na Tabela C.1. Perfis sintéticos; não indica autorização operacional.')
profiles=read_profiles(ROOT/'cenarios_24h.csv')
st.sidebar.header('Configuração')
c=st.sidebar.selectbox('Cenário',['C1','C2','C3'],format_func=lambda x:{'C1':'C1 — Dia típico','C2':'C2 — Sobrecarga','C3':'C3 — Calor extremo'}[x])
tap=st.sidebar.select_slider('CST fixo (posição)',options=[-2,-1,0,1,2],value=0)
st.sidebar.caption(f'{tap*2.5:+.1f}% no lado AT. CST sem tensão: ajuste somente com equipamento desenergizado, conforme procedimentos autorizados.')
model=st.sidebar.selectbox('Modelo de carga',['PQ','Z','ZIP'])
backend=st.sidebar.selectbox('Motor de fluxo',['pandapower','numpy'])
st.sidebar.caption('ZIP: 50% potência e 50% impedância. NumPy é a verificação independente.')
k21=st.sidebar.radio('k21 (fluxo de óleo)',[2.,3.]);kraft=st.sidebar.checkbox('Papel kraft não estabilizado')
scale=st.sidebar.slider('Multiplicador de demanda',.2,1.4,1.,.025)
form=st.sidebar.selectbox('Modelo térmico',['IEC','IEEE_simplificado'])
try:
    r=simulate(profiles[profiles.cenario==c],tap,model,scale,backend=backend,par=Thermal(k21=k21,kraft=kraft),form=form,normal=profiles[profiles.cenario=='C1'])
except (RuntimeError, ImportError) as e:
    st.error(str(e));st.stop()
s=summary(r);a,b,c1,d=st.columns(4);a.metric('Ponto quente máximo',f"{s['hotspot_max']:.1f} °C");b.metric('Tensão mínima B4',f"{s['v4_min']:.4f} pu");c1.metric('K máximo',f"{s['K_max']:.3f} pu");d.metric('Envelhecimento equivalente',f"{s['envelhecimento_h']:.2f} h/dia")
if (r.alarme=='CRITICO').any():st.error('Limite térmico de emergência excedido neste cenário.')
elif (r.alarme=='ALERTA').any():st.warning('Alerta: limite térmico normal, tensão ou corrente nominal excedido.')
el=r.set_index('hora');th=r.assign(hora_final=r.hora+.25).set_index('hora_final');st.subheader('Temperaturas (°C)');st.line_chart(th[['oleo_c','hotspot_c','ambiente_c']].assign(limite_normal=120,limite_emergencia=140));st.subheader('Tensão da barra 4 (pu)');st.line_chart(el[['v4_pu']].assign(minimo=.93,maximo=1.05));st.subheader('Carregamento e envelhecimento');st.line_chart(el[['K']]);st.line_chart(th[['FAA']]);st.subheader('Alarmes por intervalo de 15 min');st.dataframe(r[['hora','hotspot_c_max','v4_pu','alarme']],hide_index=True);st.download_button('Exportar simulação CSV',r.to_csv(index=False),'simulacao.csv','text/csv')
for f,title in [('validacao_AP2.csv','Validação numérica AP2 (caso base)'),('tapes_sazonais.csv','Capacidade por modelo de carga'),('monte_carlo_resumo.csv','Incerteza — resultados pré-calculados (PQ)'),('comparacao_termica.csv','Comparação térmica pré-calculada')]:
    path=ROOT/('resultados_pp' if backend=='pandapower' else 'resultados')/f
    if not path.exists():path=ROOT/'resultados'/f
    if path.exists():
        with st.expander(title):st.dataframe(pd.read_csv(path),hide_index=True)
st.caption('Os limites são critérios de triagem do parecer; não constituem avaliação completa das normas. Dados pré-calculados identificam o motor utilizado e não mudam com os controles. IEEE_simplificado não representa a norma IEEE completa.')
