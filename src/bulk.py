"""Exploratory bulk RNA-seq: log-CPM Welch tests and directional ORA."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, hypergeom


def bh(p):
    p = np.asarray(p, dtype=float)
    if p.ndim != 1 or not np.isfinite(p).all() or ((p < 0) | (p > 1)).any():
        raise ValueError('Invalid p-values')
    if not len(p):
        return p.copy()
    order = np.argsort(p)
    q = np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    out = np.empty_like(q); out[order] = np.minimum(q,1)
    return out


def align(counts, metadata):
    if not counts.index.is_unique or not counts.columns.is_unique or not metadata.index.is_unique:
        raise ValueError('Duplicate sample or gene identifiers')
    if counts.index.hasnans or metadata.index.hasnans or counts.columns.hasnans:
        raise ValueError('Missing identifiers')
    if set(counts.index) != set(metadata.index) or 'group' not in metadata:
        raise ValueError('Sample mismatch or missing group')
    metadata = metadata.loc[counts.index]
    if metadata.group.isna().any() or set(metadata.group) != {'A','B'} or metadata.group.value_counts().min() < 3:
        raise ValueError('Require groups A and B with at least three independent samples each')
    a = counts.to_numpy(dtype=float)
    if not np.isfinite(a).all() or (a<0).any() or (a!=np.floor(a)).any() or (a.sum(axis=1)<=0).any():
        raise ValueError('Counts must be finite nonnegative integers with positive library totals')
    return counts.astype(float), metadata


def log_cpm(counts):
    return np.log2(counts.div(counts.sum(axis=1),axis=0)*1e6+1)


def differential(counts, metadata, min_count=10, min_samples=3):
    counts, metadata = align(counts,metadata)
    if min_count<1 or not 1<=min_samples<=len(counts):
        raise ValueError('Invalid filtering parameters')
    keep = (counts>=min_count).sum(axis=0)>=min_samples
    if not keep.any():
        raise ValueError('No genes pass the filter')
    # Normalize before filtering to preserve full library denominators.
    x=log_cpm(counts).loc[:,keep]
    a=x.loc[metadata.group=='A']; b=x.loc[metadata.group=='B']
    effect=a.mean()-b.mean()
    # Constant groups can make Welch's statistic undefined; do not test these genes.
    valid=(a.var()>0)&(b.var()>0)
    p=np.ones(x.shape[1]); p[valid.to_numpy()]=ttest_ind(a.loc[:,valid],b.loc[:,valid],axis=0,equal_var=False).pvalue if valid.any() else []
    p=np.where(np.isfinite(p),p,1.)
    table=pd.DataFrame({'gene':x.columns,'delta_mean_log2_cpm':effect.to_numpy(),'p_value':p,'q_value':bh(p),'tested_welch':valid.to_numpy()})
    return table.sort_values(['q_value','gene']).reset_index(drop=True), x


def enrich(de, sets, q_cutoff=.05, effect_cutoff=1.):
    if not 0<q_cutoff<=1 or effect_cutoff<0:
        raise ValueError('Invalid selection thresholds')
    if not {'pathway','gene'}<=set(sets.columns) or sets[['pathway','gene']].isna().any().any() or sets.duplicated(['pathway','gene']).any():
        raise ValueError('Invalid or duplicate pathway membership')
    universe=set(de.loc[de.tested_welch,'gene']); rows=[]
    if not universe:
        raise ValueError('No testable genes')
    for direction, sign in [('A_higher',1),('B_higher',-1)]:
        selected=set(de.loc[de.tested_welch & (de.q_value<=q_cutoff) & (sign*de.delta_mean_log2_cpm>effect_cutoff),'gene'])
        for name,g in sets.groupby('pathway',sort=True):
            members=set(g.gene)&universe
            if not members: continue
            k=len(members&selected)
            p=float(hypergeom.sf(k-1,len(universe),len(members),len(selected))) if selected else 1.
            rows.append(dict(direction=direction,pathway=name,universe_size=len(universe),set_size=len(members),selected_size=len(selected),overlap=k,p_value=p,overlap_genes=';'.join(sorted(members&selected))))
    if not rows: raise ValueError('No pathway overlaps the tested universe')
    out=pd.DataFrame(rows); out['q_value']=bh(out.p_value)
    return out.sort_values(['q_value','direction','pathway']).reset_index(drop=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['counts','metadata','sets','out']: p.add_argument('--'+name,required=True)
    p.add_argument('--synthetic',action='store_true'); args=p.parse_args()
    counts=pd.read_csv(args.counts,index_col=0); meta=pd.read_csv(args.metadata,index_col=0); sets=pd.read_csv(args.sets)
    de,x=differential(counts,meta); ora=enrich(de,sets)
    out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    de.to_csv(out/'differential.csv',index=False); ora.to_csv(out/'enrichment.csv',index=False)
    x.to_csv(out/'log_cpm.csv')
    summary=dict(samples=len(x),genes_input=counts.shape[1],genes_retained=x.shape[1],genes_tested=int(de.tested_welch.sum()),fdr_below_0_05=int((de.q_value<.05).sum()),pathway_direction_tests=len(ora),pathway_fdr_below_0_05=int((ora.q_value<.05).sum()),synthetic=args.synthetic)
    pd.DataFrame([summary]).to_csv(out/'summary.csv',index=False)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(11,4.8),layout='constrained')
    significant=de.q_value<.05
    ax[0].scatter(de.delta_mean_log2_cpm,-np.log10(np.maximum(de.q_value,1e-300)),c=np.where(significant,'#a44952','#8297a8'),s=20,alpha=.8)
    ax[0].axhline(-np.log10(.05),ls='--',color='gray'); ax[0].set(xlabel='A − B mean log2(CPM + 1)',ylabel='−log10(BH q)',title='Exploratory expression differences')
    top=ora.head(8).iloc[::-1]; ax[1].barh(top.pathway+' / '+top.direction,-np.log10(np.maximum(top.q_value,1e-300)),color='#467e91'); ax[1].set(xlabel='−log10(BH q)',title='Directional over-representation')
    fig.suptitle('Synthetic demonstration' if args.synthetic else 'Exploratory bulk RNA-seq',fontweight='bold'); fig.savefig(out/'preview.png',dpi=160); plt.close(fig)
    print(summary)

if __name__=='__main__': main()
