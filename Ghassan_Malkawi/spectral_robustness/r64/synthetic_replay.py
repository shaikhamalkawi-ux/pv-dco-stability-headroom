"""Generate purely synthetic operands for the unchanged exact verifier's CLI.
No historical or measured input is used. Not an R64 operating point.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from modal_certificate import components, nominal, propose
from exact_verify import main

def generate(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    (out/'operands').mkdir()
    rows=[]
    for name, A in [('synthetic', np.diag([-0.015625, -1.])),
                    ('synthetic_crossing', np.diag([0.015625, -1.]))]:
        d=np.array([1., 0.]); C=components(A,d)
        count,u,_=nominal(C)
        data=dict(A=A,d=d,p=C['p'],V=C['V'],W=C['W'],balance_exponents=C['ex'],u_nominal=u)
        row=dict(case=name, block='quotient', count=count, multiplicity=1, dimension=2, operand=name+'.npz')
        if name=='synthetic':
            for method in ('unweighted','unstructured','structured'):
                r,v,_=propose(C,method); data['r_'+method]=r; data['u_'+method]=v; row[method]=r
        rows.append(row); np.savez(out/'operands'/row['operand'],**data)
    pd.DataFrame(rows).to_csv(out/'BLOCKS.csv',index=False)
    pd.DataFrame([dict(case='synthetic',exemplar='crossing',certified_changed=True,relative_radius_upper=0.03125,certified_count=1)]).to_csv(out/'WITNESSES.csv',index=False)
    main(out)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('output_directory');generate(parser.parse_args().output_directory)
