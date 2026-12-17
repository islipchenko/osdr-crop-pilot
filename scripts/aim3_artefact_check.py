"""Aim 3 artefact checks on the tomato-root reversal.
1. Quantifier: STAR vs RSEM counts.
2. DE method: DESeq2 vs a simple limma-voom-like linear model on log-CPM (statsmodels OLS with light covariate).
3. Baseline-expression strata: does the anti-correlation hold at every expression level?
4. Sign-flip sanity: is the Arabidopsis contrast direction as deposited (FLT vs GC) consistent with known flight-induced genes?
"""
import pandas as pd, numpy as np
from scipy.stats import spearmanr, fisher_exact
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import statsmodels.api as sm

RAW = "raw/"; OUT = "out/"
rs = pd.read_csv(RAW + "GLDS-709_rna_seq_bulkRNASeq_v2_runsheet.csv").set_index("Sample Name")
meta = pd.DataFrame({"flight": rs["Factor Value[Spaceflight]"].map({"Space Flight": "FLT", "Ground Control": "GC"}),
                     "light": rs["Factor Value[light regimen]"].str.replace("-rich", ""),
                     "tissue": ["Root" if "Root" in s else "Leaf" for s in rs.index]})
root = meta[meta.tissue == "Root"]

def deseq(counts):
    c = counts[root.index].T; c = c.loc[:, (c > 0).sum() >= 3]; c = c.loc[:, c.sum() >= 10]
    dds = DeseqDataSet(counts=c.round().astype(int), metadata=root, design="~ light + flight", quiet=True); dds.deseq2()
    st = DeseqStats(dds, contrast=["flight", "FLT", "GC"], quiet=True); st.summary()
    return st.results_df

def voomish(counts):
    c = counts[root.index]; c = c[(c > 0).sum(axis=1) >= 3]; c = c[c.sum(axis=1) >= 10]
    cpm = np.log2(c / c.sum() * 1e6 + 0.5)
    X = pd.get_dummies(root[["light", "flight"]], drop_first=True).astype(float); X = sm.add_constant(X)
    res = []
    for g, y in cpm.iterrows():
        f = sm.OLS(y.values, X.values).fit()
        res.append((g, f.params[list(X.columns).index("flight_GC")] * -1, f.pvalues[list(X.columns).index("flight_GC")], y.mean()))
    r = pd.DataFrame(res, columns=["gene", "log2FoldChange", "pvalue", "baseMeanLogCPM"]).set_index("gene")
    from statsmodels.stats.multitest import multipletests
    r["padj"] = multipletests(r.pvalue, method="fdr_bh")[1]
    return r

star = pd.read_csv(RAW + "GLDS-709_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv", index_col=0)
rsem = pd.read_csv(RAW + "GLDS-709_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv", index_col=0)
tom = {"STAR+DESeq2": pd.read_csv(OUT + "tomato_Root_FLTvGC.csv", index_col=0),
       "RSEM+DESeq2": deseq(rsem),
       "STAR+OLS-logCPM": voomish(star)}

# Arabidopsis root: OSD-427 WT
hdr = pd.read_csv(RAW + "GLDS-427_rna_seq_differential_expression.csv", nrows=0).columns
c427 = "(Wild Type & Space Flight & root)v(Wild Type & Ground control & root)"
a = pd.read_csv(RAW + "GLDS-427_rna_seq_differential_expression.csv", usecols=[hdr[0], f"Log2fc_{c427}", f"Adj.p.value_{c427}"]).set_index(hdr[0])
a.columns = ["alfc", "apadj"]
orth = pd.read_csv(RAW + "tomato_ath_orthologs.tsv", sep="\t"); orth.columns = ["sl", "at", "type", "pid", "conf"]
o11 = orth[orth.type == "ortholog_one2one"]

print("=== Check 1 & 2: quantifier and DE method (Arabidopsis OSD-427 WT root vs tomato root) ===")
for name, t in tom.items():
    m = o11.merge(t[["log2FoldChange", "padj"]], left_on="sl", right_index=True).merge(a, left_on="at", right_index=True)
    m["asig"] = m.apadj < 0.05; m["tsig"] = m.padj < 0.05
    both = m[m.asig & m.tsig]
    conc = (np.sign(both.alfc) == np.sign(both.log2FoldChange)).mean()
    A = (m.asig & m.tsig).sum(); B = (m.asig & ~m.tsig).sum(); C = (~m.asig & m.tsig).sum(); D = (~m.asig & ~m.tsig).sum()
    OR, p = fisher_exact([[A, B], [C, D]])
    rho = spearmanr(m[m.asig].alfc, m[m.asig].log2FoldChange)[0]
    print(f"  {name:18s} tomato DEGs={int(t.padj.lt(0.05).sum()):5d}  shared={len(both):4d}  OR={OR:.2f} p={p:.1e}  concordance={conc:.0%}  rho(athDEG)={rho:+.3f}")

print("\n=== Check 3: baseline-expression strata (STAR+DESeq2) ===")
t = tom["STAR+DESeq2"]
m = o11.merge(t[["log2FoldChange", "padj", "baseMean"]], left_on="sl", right_index=True).merge(a, left_on="at", right_index=True)
m["asig"] = m.apadj < 0.05
m["stratum"] = pd.qcut(np.log10(m.baseMean + 1), 4, labels=["low", "mid-low", "mid-high", "high"])
for s, g in m.groupby("stratum", observed=True):
    ga = g[g.asig]; both = ga[ga.padj < 0.05]
    conc = (np.sign(both.alfc) == np.sign(both.log2FoldChange)).mean() if len(both) else np.nan
    print(f"  {s:9s} n={len(g):4d}  rho(all)={spearmanr(g.alfc, g.log2FoldChange)[0]:+.3f}  rho(athDEG)={spearmanr(ga.alfc, ga.log2FoldChange)[0]:+.3f} (n={len(ga)})  shared DEGs={len(both)} concordance={conc:.0%}")

print("\n=== Check 4: direction sanity on known flight-induced Arabidopsis genes ===")
# Genes repeatedly reported UP in spaceflight in Arabidopsis roots/seedlings (Paul et al., Choi et al.): HSPs, hypoxia markers
known_up = {"AT1G53540": "HSP17.6C", "AT2G29500": "HSP17.6B", "AT5G12030": "HSP17.6A", "AT3G46230": "HSP17.4", "AT1G74310": "HSP101",
            "AT4G33070": "PDC1", "AT5G54960": "PDC2", "AT1G77120": "ADH1", "AT3G10040": "HRA1", "AT1G17290": "AlaAT1"}
for g, n in known_up.items():
    if g in a.index:
        row = a.loc[g]
        tomo = o11[o11["at"] == g].sl.values
        tval = t.loc[tomo[0], "log2FoldChange"] if len(tomo) and tomo[0] in t.index else np.nan
        print(f"  {n:9s} Arabidopsis OSD-427 root log2FC={row.alfc:+.2f} (padj={row.apadj:.2g})   tomato root ortholog log2FC={tval:+.2f}")
