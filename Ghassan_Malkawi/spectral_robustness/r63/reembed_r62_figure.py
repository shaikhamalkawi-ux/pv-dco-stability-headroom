from pathlib import Path
import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path('parent')
plt.rcParams['pdf.fonttype']=42
x=pd.read_csv(p/'results/CASES.csv');g=x[x.representation=='grouped'];b=pd.read_csv(p/'results/BRACKETS.csv')
fig,ax=plt.subplots(1,2,figsize=(10.6,4.3),gridspec_kw={'width_ratios':[1.28,1]},layout='constrained')
for mask,lab,marker,color in [(g.reference_alpha<0,'Reference stable','o','#24557C'),(g.reference_alpha>0,'Reference unstable','^','#AC4D35')]:
 ax[0].scatter(g.loc[mask,'reference_alpha'],g.loc[mask,'generic_zero_alpha'],s=20,marker=marker,alpha=.72,label=lab,color=color,edgecolors='none')
lo=min(g.reference_alpha.min(),g.generic_zero_alpha.min())-.05;hi=g.reference_alpha.max()+.06
ax[0].plot([lo,hi],[lo,hi],ls='--',color='.45',lw=1,label='Exact agreement');ax[0].axhline(0,color='.1',lw=.9);ax[0].axvline(0,color='.1',lw=.9);ax[0].set(xlabel=r'Full-reference spectral abscissa (s$^{-1}$)',ylabel=r'Zero-shift estimate (s$^{-1}$)',title='(a) Partial-spectrum decision gap',xlim=(lo,hi),ylim=(lo,hi));ax[0].legend(loc='upper left',fontsize=8,frameon=False);ax[0].grid(alpha=.15)
labels=['Zero shift','Four shifts'];passed=[153,246];rejected=[93,0];y=np.arange(2)
ax[1].barh(y,passed,color='#24557C',label='Admitted bracket');ax[1].barh(y,rejected,left=passed,color='#E1C4B5',edgecolor='#AC4D35',hatch='///',label='Rejected: modes above upper edge');
for j,(a,c) in enumerate(zip(passed,rejected)):
 ax[1].text(a/2,j,str(a),ha='center',va='center',color='white',fontweight='bold');
 if c:ax[1].text(a+c/2,j,str(c),ha='center',va='center',color='#652C20',fontweight='bold')
ax[1].set(yticks=y,yticklabels=labels,xlim=(0,246),xlabel='Model points (n = 246)',title='(b) Two-count bracket audit');ax[1].invert_yaxis();ax[1].legend(loc='lower center',bbox_to_anchor=(.5,-.37),fontsize=8,frameon=False);ax[1].grid(axis='x',alpha=.18)
fig.savefig(Path('r63_source/figures/sparse_bracket_r62.pdf'),bbox_inches='tight');plt.close(fig)
