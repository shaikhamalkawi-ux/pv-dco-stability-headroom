"""Fresh short-horizon R55 search, using the retained solver and exact projected inputs."""
import argparse, json
from fractions import Fraction as F
from r55 import search

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--case', choices=['C011','C083'], default='C011')
    ap.add_argument('--step-us', choices=['0.25','0.50'], default='0.50')
    ap.add_argument('--horizon-us', type=F, default=F(10))
    a=ap.parse_args()
    if not 0 < a.horizon_us <= 20000: ap.error('horizon must be in (0, 20000] us')
    factor='1/2' if a.case=='C011' else '1/16'
    r,w=search(a.case+'_upper_new',factor,F(a.step_us)/1000000,a.horizon_us/1000000)
    keys=['case','step_us','horizon_us','certified_us','steps','decision','max_A_upper','max_P_upper','stop']
    print(json.dumps({k:r[k] for k in keys},indent=2))
if __name__=='__main__': main()
