from pathlib import Path
import shutil,zipfile,subprocess,sys
p=Path(__file__).resolve().parent; dest=p.parent/'r16'
if dest.exists(): raise SystemExit('Use a separate writable directory with no sibling r16; existing inputs will not be overwritten.')
shutil.copytree(p/'inputs'/'r16',dest)
with zipfile.ZipFile(dest/'inputs'/'PV32_R12R1_Local_Engineering_Evaluator.zip') as z: z.extractall(dest/'app')
shutil.copy2(dest/'inputs'/'transient_gridframe.py',dest/'app'/'transient_gridframe.py')
subprocess.run([sys.executable,str(p/'make_switch.py')],check=True)
subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC',str(p/'combined_transition.cpp'),'-o',str(p/'combined_transition.so')],check=True)
