# Methods

1. Input validation requires unique identifiers, matched metadata, finite nonnegative integer counts and nonzero library sizes. Each group requires at least three independent samples.
2. Normalize each sample using all input genes: log2(1 + 1e6 * count / total count). Retain genes with at least 10 counts in at least 3 samples by default.
3. Compare A and B using two-sided Welch tests. Genes with zero variance in either group are conservatively left untested (p=1), and retained genes define the BH adjustment family. Effects are differences of mean transformed expression.
4. For each direction, select tested genes with q <= 0.05 and signed effect > 1. Intersect each supplied gene set with the tested universe. Calculate the upper-tail hypergeometric probability of observing at least the selected overlap. Adjust jointly across all eligible gene-set/direction tests by BH. Empty selections yield p=1.
5. This procedure is an exploratory example, not a substitute for count-based differential analysis or a formal pathway activity model. Gene length, expression-dependent detection, compositional effects and gene correlation can bias ORA. Independent samples, a suitable experimental design and appropriate background are necessary.

All demonstration data are generated locally from a fixed random seed. No original research data are used.
