from pathlib import Path
import itertools,subprocess,sys
p=Path(__file__).resolve().parent
for case,d,ramp in itertools.product(['C011:T_minus5','C007:joint','C083:T_minus5'],[1,1.022],[0,.5,2]):
 subprocess.run([sys.executable,str(p/'transition.py'),'--case',case,'--initial',str(d),'--ramp',str(ramp)],check=True)
for d,ramp,ref in [(1.022,2,True),(1.022,5,False),(1.022,5,True),(1.030,2,False)]:
 cmd=[sys.executable,str(p/'transition.py'),'--case','C011:T_minus5','--initial',str(d),'--ramp',str(ramp)]+(['--refine'] if ref else []);subprocess.run(cmd,check=True)
for case,d0,d1,ramp,step,sw,dur in [(c,1.022,1.05,2,h,w,8) for c in ['C011:T_minus5','C083:T_minus5'] for w,h in [(0,.5),(1,.5),(1,.25)]]+[('C011:T_minus5',1.022,1.022,0,.25,1,.4),('C011:T_minus5',1.030,1.05,2,.25,1,8)]:
 subprocess.run([sys.executable,str(p/'switch_transition.py'),'--case',case,'--initial',str(d0),'--target',str(d1),'--ramp',str(ramp),'--step',str(step),'--switch',str(sw),'--duration',str(dur)],check=True)
