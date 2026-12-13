from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt,numpy as np,pandas as pd
R=Path(__file__).resolve().parent;a=pd.read_csv(R/'outputs/STATIC_MARGIN.csv');b=pd.read_csv(R/'outputs/DYNAMIC_SUMMARY.csv');bound=pd.read_csv(R/'outputs/SOURCE_CURRENT_FLOOR.csv').headroom_upper_pct.min()
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42})
fig,ax=plt.subplots(figsize=(6.55,3.9),layout='constrained');styles={'fixed':('0.40','x','--','Fixed reference'),'2pct':('#b07921','s',':','Within ±2%'),'3pct':('#7b5ea7','^','-.','Within ±3%'),'5pct':('#007c78','o','-','Within ±5%'),'unrestricted':('#22558c','D','-','No added voltage band')}
for name,(c,m,ls,lab) in styles.items():
 q=a[a.band==name];ax.plot(q.xg,q.headroom_pct,marker=m,ls=ls,color=c,label=lab,lw=1.4,ms=3.8)
for name,c,m in [('5pct','#007c78','o'),('unrestricted','#22558c','D')]:
 q=b[b.bands.str.split(';').map(lambda x:name in x)];ax.scatter(q.xg,q.min_headroom,facecolors='none',edgecolors=c,marker=m,s=66,lw=1.1,zorder=5)
ax.axhline(0,color='.3',lw=.8);ax.axhline(bound,color='#b04438',ls='--',lw=1.15,label=f'Source-side ceiling ({bound:.3f}%)');ax.set(xlabel=r'Grid reactance $x=X_{g,pu}$ (weaker grid to the right)',ylabel='Best common headroom (%)',ylim=(-10,4.15),xlim=(.075,.845));ax.grid(alpha=.18);ax.legend(loc='lower left',ncol=2,fontsize=7.4,frameon=True);ax.text(.64,-3.1,'No positive\nstatic headroom',fontsize=8,color='#22558c');ax.text(.09,3.67,'Open markers: all 360 spectra and screens passed',fontsize=7.8);fig.savefig(R/'figures/operating_margin.pdf',bbox_inches='tight');fig.savefig(R/'figures/operating_margin.png',dpi=220,bbox_inches='tight')
