from pathlib import Path
import pandas as pd
r=Path(__file__).resolve().parent
f=pd.concat([pd.read_csv(r/'qa/shards'/f'shard_{i}.csv',float_precision='round_trip') for i in range(4)],ignore_index=True)
k=['id','variant','xg']
assert len(f)==2880 and not f.duplicated(k).any() and f.status.eq('ADMITTED_NUMERIC').all()
f.sort_values(k).to_csv(r/'outputs/PCC_SPECTRA.csv',index=False,float_format='%.16g')
