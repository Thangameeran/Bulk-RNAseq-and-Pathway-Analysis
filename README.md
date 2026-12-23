# Bulk RNA-seq and Pathway Analysis

A reproducible, AI-assisted demonstration of exploratory bulk transcriptomics methods, accompanying the research portfolio of Shaik Ismail Mohammed Thangameeran. This is newly implemented demonstration code, not the original analysis code of any publication.

## Workflow

- Align independent sample metadata and raw integer counts.
- Normalize full-library counts to log2(CPM + 1), then retain genes detected above the minimum count threshold.
- Compare group A against B using Welch tests on normalized expression, with Benjamini–Hochberg adjustment.
- Perform directional hypergeometric over-representation analysis (ORA) using the tested gene universe and supplied pathway memberships.
- Save normalized expression, differential results, enrichment results and a figure.

![Synthetic workflow preview](results/synthetic_demo/preview.png)

## Run

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python examples/generate_synthetic.py
python src/bulk.py --counts examples/synthetic_counts.csv --metadata examples/synthetic_metadata.csv --sets examples/synthetic_sets.csv --out results/synthetic_demo --synthetic
```

Input counts have one sample per row, genes in columns and sample ID in the first column. Metadata has sample IDs and a `group` column (A or B). Gene-set membership has `pathway` and `gene` columns. The workflow requires at least three independent samples per group.

## Scientific scope and limitations

The included 24 samples, 60 genes and four gene sets are entirely synthetic. Differences are deliberately planted, not biological findings. The expression effect is a difference of mean log2(CPM + 1), not an estimated count-model log fold change. Welch tests are exploratory and do not model count dispersion, covariates, batch effects, paired designs or compositional bias. Use an appropriate count-based model (e.g. DESeq2 or edgeR) for confirmatory research. The ORA assumes a suitable tested background and exchangeability of gene selection; overlapping sets and gene dependence limit interpretation. No clinical inference is supported. See [methods](docs/METHODS.md).

## Related research

[Examining Transcriptomic Alterations in Rat Models of Intracerebral Hemorrhage and Severe Intracerebral Hemorrhage](https://doi.org/10.3390/biom14060678) — related research context only; this package does not reproduce the article.

[Research profile](https://github.com/Thangameeran) | [EBV Foundation Model Atlas](https://github.com/Thangameeran/EBV-foundation-model-atlas)

Software licensing is pending author approval; no third-party gene-set databases are bundled.
