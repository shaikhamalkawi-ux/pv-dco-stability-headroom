from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import pandas as pd
D=pd.read_csv('results/ROUTES_r0.csv');v=D[D.method=='staged'].locator_calls.value_counts().sort_index();assert v.to_dict()=={1:153,2:93}
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'font.family':'DejaVu Sans'})
f,ax=plt.subplots(figsize=(7.6,3.5));ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off')
def box(x,y,w,h,txt,color='#eaf0f4',size=10):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.012',fc=color,ec='#466274',lw=.9));ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=size)
box(.32,.79,.36,.15,'Required spectral output')
for x,txt,lower in [(.025,'Sign only','Direct count /\nfull grouped spectrum'),(.355,'Abscissa bracket','Count-only expansion\nand bisection'),(.685,'Bracket + mode','Sequential fixed shifts\n+ count acceptance')]:
 box(x,.54,.29,.13,txt);box(x,.28,.29,.16,lower,'#edf4ee',9);ax.annotate('',xy=(x+.145,.68),xytext=(.5,.79),arrowprops=dict(arrowstyle='->',lw=.9,color='#466274'));ax.annotate('',xy=(x+.145,.45),xytext=(x+.145,.54),arrowprops=dict(arrowstyle='->',lw=.9,color='#466274'))
ax.text(.83,.20,'153 stopped after 1 shift\n93 stopped after 2 shifts',ha='center',va='center',fontsize=9,color='#173b50');ax.text(.5,.055,'339 staged sparse calls vs 984 fixed-four calls; 246/246 checked brackets',ha='center',va='center',fontsize=10,fontweight='medium');f.tight_layout(pad=.5);f.savefig('r63_source/figures/task_search_r63.pdf',bbox_inches='tight');plt.close(f)
