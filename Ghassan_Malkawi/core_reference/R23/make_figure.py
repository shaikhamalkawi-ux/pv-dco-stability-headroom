"""Generate vector illustration of static intervals and finite dynamic checks."""
from pathlib import Path
import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R=Path(__file__).resolve().parent
plt.rcParams.update({'font.size':8.2,'font.family':'DejaVu Sans','pdf.fonttype':42,'ps.fonttype':42,'axes.labelsize':8.5,'xtick.labelsize':7.8,'ytick.labelsize':7.8,'legend.fontsize':7.2})
c=pd.read_csv(R/'outputs/COMMON_REFERENCE_FEASIBILITY.csv').query('group=="three_variants"')
s=pd.read_csv(R/'outputs/COMMON_STATIC_INTERVALS.csv').query('group=="three_variants"')
d=pd.read_csv(R/'outputs/DYNAMIC_COVERAGE.csv').query('group=="three_variants"')
fig,ax=plt.subplots(figsize=(3.65,3.25))
ax.axhline(1,ls='--',lw=.8,color='0.5',zorder=0)
for r in s.itertuples(index=False):
 ax.vlines(r.xg,r.D_low,r.D_high,color='#456b9e',lw=1.9,zorder=1)
 ax.plot(r.xg,r.D_low,'o',color='#456b9e',ms=2.8,zorder=2)
 ax.plot(r.xg,r.D_high,'o',mfc=('#456b9e' if r.high_closed else 'white'),mec='#456b9e',ms=3.4,zorder=2,mew=.8)
q=c[c.common_static_components==0];ax.scatter(q.xg,q.D_current_min,marker='x',s=18,color='#b35434',lw=1.1,zorder=3)
a=d[d.new_accepted==360];b=d[d.new_accepted<360];ax.scatter(a.xg,a.D_ref,marker='D',s=17,facecolor='#196b46',edgecolor='white',linewidth=.45,zorder=4);ax.scatter(b.xg,b.D_ref,marker='s',s=20,facecolor='white',edgecolor='#b35434',linewidth=1,zorder=4)
ax.set(xlabel=r'Grid reactance $x=X_{g,pu}$',ylabel=r'Common PCC reference $D$ (pu)',xlim=(.065,.855),ylim=(.985,1.155));ax.set_xticks([.1,.2,.3,.4,.5,.6,.7,.8]);ax.grid(axis='y',lw=.5,alpha=.22)
handles=[Line2D([0],[0],color='#456b9e',lw=1.8,marker='o',markersize=3,label='Common static interval'),Line2D([0],[0],color='#b35434',marker='x',ls='None',markersize=5,label='Current minimum; no static set'),Line2D([0],[0],marker='D',color='#196b46',ls='None',markersize=4,label='360/360 dynamic + electrical'),Line2D([0],[0],marker='s',mfc='white',mec='#b35434',color='#b35434',ls='None',markersize=4,label='Tested; not all accepted')]
ax.legend(handles=handles,loc='upper left',frameon=True,framealpha=.95,edgecolor='.85',borderpad=.45,labelspacing=.35,handlelength=1.6)
fig.tight_layout(pad=.6);fig.savefig(R/'figures/pcc_reference_feasibility.pdf',metadata={'CreationDate':None,'ModDate':None,'Title':'Common PCC reference feasibility'});fig.savefig(R/'figures/pcc_reference_feasibility.png',dpi=240);plt.close(fig)
