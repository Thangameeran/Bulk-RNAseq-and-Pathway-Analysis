from pathlib import Path
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
rng=np.random.default_rng(20261223)
n=24; genes=[f'GENE_{i:02}' for i in range(1,61)]; ids=[f'S{i:02}' for i in range(1,n+1)]
base=rng.uniform(70,500,60); means=np.tile(base,(n,1)); means[:12,:8]*=4; means[12:,8:16]*=4
means*=rng.uniform(.7,1.4,(n,1)); counts=rng.poisson(means*rng.gamma(20,1/20,means.shape))
pd.DataFrame(counts,index=pd.Index(ids,name='sample_id'),columns=genes).to_csv(out/'synthetic_counts.csv')
pd.DataFrame({'group':['A']*12+['B']*12},index=pd.Index(ids,name='sample_id')).to_csv(out/'synthetic_metadata.csv')
sets={'SET_ALPHA':genes[:10],'SET_BETA':genes[8:18],'SET_GAMMA':genes[24:39],'SET_DELTA':genes[40:55]}
pd.DataFrame([(s,g) for s,gs in sets.items() for g in gs],columns=['pathway','gene']).to_csv(out/'synthetic_sets.csv',index=False)
