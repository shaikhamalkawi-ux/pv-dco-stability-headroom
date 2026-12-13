from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'legend.fontsize':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,axs=plt.subplots(1,2,figsize=(8.4,3.3),layout='constrained')
ax=axs[0]
for tag,label,style in [('C011_T_minus5_d1.022_r0','Step','-'),('C011_T_minus5_d1.022_r0.5','0.5 s ramp','--'),('C011_T_minus5_d1.022_r2_refined','2 s ramp','-.'),('C011_T_minus5_d1.022_r5_refined','5 s ramp',':')]:
 a=pd.read_csv(P/'outputs'/f'{tag}.csv');a=a[a.t_s<=1.5];ax.plot(a.t_s,a.current_pu,label=label,ls=style,lw=1.4)
ax.axhline(1,color='black',lw=1,ls='--');ax.axvline(.2,color='.5',lw=.8,ls=':');ax.set(xlabel='Time (s)',ylabel='Current magnitude / base',title='(a) Averaged trajectories, C011 colder');ax.legend(loc='lower left',frameon=False);ax.grid(alpha=.2);ax.ticklabel_format(axis='y',style='plain',useOffset=False)
ax=axs[1]
for tag,label,style in [('C011_T_minus5_d1.022_to1.05_r2_s1_h0.25','1.022 → 1.05','-'),('C011_T_minus5_d1.022_to1.022_r0_s1_h0.25','Hold 1.022','--'),('C011_T_minus5_d1.03_to1.05_r2_s1_h0.25','1.030 → 1.05','-.')]:
 a=np.load(P/'switch_results'/f'{tag}.npz')['tele'];a=a[(a[:,0]>0)&(a[:,0]<=1.5)];ax.plot(a[:,0],a[:,2],label=label,ls=style,marker='.',markersize=2,lw=1.3)
ax.axhline(1,color='black',lw=1,ls='--');ax.axvline(.2,color='.5',lw=.8,ls=':');ax.set(xlabel='20 ms window end (s)',ylabel='Maximum stage current / base',title='(b) Joint ideal PWM, C011 colder');ax.legend(loc='lower left',frameon=False);ax.grid(alpha=.2);ax.ticklabel_format(axis='y',style='plain',useOffset=False)
(P/'figures').mkdir(exist_ok=True);fig.savefig(P/'figures/transition_audit.pdf',bbox_inches='tight');fig.savefig(P/'figures/transition_audit.png',dpi=220,bbox_inches='tight')
