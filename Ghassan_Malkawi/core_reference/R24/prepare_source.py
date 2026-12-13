import sys
from pathlib import Path
import r23_static
sys.modules['static_analysis']=r23_static
from r23_spectral import prepare
if __name__=='__main__':prepare(Path(sys.argv[1]),Path(sys.argv[2]))
