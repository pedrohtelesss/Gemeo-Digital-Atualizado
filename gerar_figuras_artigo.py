import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from pathlib import Path
R=Path(__file__).resolve().parent;O=R/'manuscript_figures';O.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':9,'axes.labelsize':9,'legend.fontsize':8,'figure.dpi':150})
s=pd.read_csv(R/'resultados/series_15min.csv');m=pd.read_csv(R/'resultados/monte_carlo_amostras.csv');cap=pd.read_csv(R/'resultados/capacidade.csv');summ=pd.read_csv(R/'resultados/resumo_cenarios.csv')
def save(f,n):f.tight_layout(pad=.7);f.savefig(O/f'{n}.png',dpi=400,bbox_inches='tight');plt.close(f)
f,ax=plt.subplots(figsize=(3.65,2.5));
for c,g in s.query("tap==0 and modelo_carga=='PQ'").groupby('cenario'):ax.plot(g.hora+.25,g.hotspot_c,label=c)
for lim in [120,140]:ax.axhline(lim,color='gray',ls='--',lw=.7)
ax.set(xlabel='Local time (h)',ylabel='Hot-spot temperature (°C)',xlim=(0,24));ax.legend(ncol=3);ax.grid(alpha=.2);save(f,'hotspot')
f,ax=plt.subplots(figsize=(3.65,2.5));
for mod,style in [('PQ','-'),('Z','--'),('ZIP',':')]:
 for t,col in [(0,'#356ba4'),(-1,'#b44a34')]:
  g=s.query("cenario=='C2' and modelo_carga==@mod and tap==@t");ax.plot(g.hora+.25,g.hotspot_c,ls=style,color=col,label=f'{mod}, {t}')
ax.axhline(140,color='gray',lw=.7);ax.set(xlabel='Local time (h)',ylabel='Hot-spot temperature (°C)',xlim=(15,23));ax.legend(ncol=2,fontsize=7);ax.grid(alpha=.2);save(f,'tap')
f,ax=plt.subplots(figsize=(3.65,2.5));
for t,col in [(0,'#356ba4'),(-1,'#b44a34')]:
 g=m.query("cenario=='C2' and tap==@t");ax.hist(g.hotspot_max,bins=np.arange(120,166,2),alpha=.55,label=f'Tap {t}',color=col)
ax.axvline(140,color='black',ls='--',lw=1);ax.set(xlabel='Maximum hot spot (°C)',ylabel='Sample count');ax.legend();save(f,'mc')
f,ax=plt.subplots(figsize=(3.65,2.5));
for mod,style in [('PQ','o-'),('Z','s--'),('ZIP','^:')]:
 g=cap.query("cenario=='C1' and modelo_carga==@mod and limite_c==140").sort_values('tap');ax.plot(g.tap,g.pico_nominal_mva,style,label=mod)
ax.set(xlabel='Fixed tap position',ylabel='Screened peak (MVA)',xticks=range(-2,3));ax.legend();ax.grid(alpha=.2);save(f,'capacity')
# simple vector-equivalent schematic at column size
f,ax=plt.subplots(figsize=(3.65,1.65));ax.axis('off');xs=[.08,.35,.64,.91];
for i,x in enumerate(xs):ax.plot([x,x],[.43,.70],color='black',lw=2);ax.text(x,.75,f'B{i+1}',ha='center');ax.text(x,.35,'138 kV' if i<2 else '13.8 kV',ha='center',fontsize=7)
for a,b in zip(xs,xs[1:]):ax.plot([a,b],[.57,.57],color='black',lw=1)
ax.text(.215,.60,'15 km',ha='center',fontsize=7);ax.text(.495,.6,'20 MVA',ha='center',fontsize=7);ax.text(.775,.60,'3 × 1.2 km',ha='center',fontsize=7)
for x,label in [(xs[2],'15%'),(xs[3],'85%')]:ax.annotate('',xy=(x,.08),xytext=(x,.43),arrowprops={'arrowstyle':'->','lw':1});ax.text(x,.01,label,ha='center',fontsize=8)
ax.set_xlim(0,1);ax.set_ylim(-.08,1);save(f,'network')
