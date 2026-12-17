"""Pilot: does the Arabidopsis spaceflight signature (OSD-37, 4 ecotypes, APH) transfer to tomato (OSD-767, Veggie)?"""
import pandas as pd, numpy as np
from scipy.stats import fisher_exact, spearmanr

RAW = "raw/"; OUT = "out/"
ECO = ["Col-0", "Cvi-0", "Ler-0", "Ws-2"]
cols = ["TAIR", "SYMBOL"] + [f"{k}_(Space Flight & {e})v(Ground Control & {e})" for e in ECO for k in ("Log2fc", "Adj.p.value")]
ath = pd.read_csv(RAW + "GLDS-37_rna_seq_differential_expression_GLbulkRNAseq.csv", usecols=cols).set_index("TAIR")
lfc = ath[[c for c in cols if c.startswith("Log2fc")]]; lfc.columns = ECO
padj = ath[[c for c in cols if c.startswith("Adj.p")]]; padj.columns = ECO
sig = (padj < 0.05)
up = sig & (lfc > 0); dn = sig & (lfc < 0)
print("Arabidopsis flight DEGs (padj<0.05) per ecotype:\n", sig.sum().to_string())
# consensus: significant and same direction in >=3 of 4 ecotypes
ath_up = up.sum(axis=1) >= 3; ath_dn = dn.sum(axis=1) >= 3
ath_any1 = sig.sum(axis=1) >= 1
print(f"Consensus (>=3/4 ecotypes): up {ath_up.sum()}, down {ath_dn.sum()}; any-ecotype DEGs {ath_any1.sum()}; tested {len(ath)}")
ath_cons = pd.Series(0, index=ath.index); ath_cons[ath_up] = 1; ath_cons[ath_dn] = -1
ath_meanlfc = lfc.mean(axis=1)

# orthologs: keep one2one + high-confidence one2many for a clean pilot
orth = pd.read_csv(RAW + "tomato_ath_orthologs.tsv", sep="\t")
orth.columns = ["sl", "at", "type", "pid", "conf"]
orth = orth.dropna(subset=["at"])
print("ortholog pairs:", len(orth), orth["type"].value_counts().to_dict())
o11 = orth[orth["type"] == "ortholog_one2one"]
print("one2one pairs:", len(o11))

res = {}
for tissue in ["Leaf", "Root"]:
    tom = pd.read_csv(OUT + f"tomato_{tissue}_FLTvGC.csv", index_col=0)
    tom_sig = tom[tom.padj < 0.05]
    m = o11.merge(tom[["log2FoldChange", "padj"]], left_on="sl", right_index=True)
    m = m.merge(pd.DataFrame({"ath_cons": ath_cons, "ath_lfc": ath_meanlfc, "ath_any": ath_any1}), left_on="at", right_index=True)
    m["tom_sig"] = m.padj < 0.05
    m["tom_dir"] = np.sign(m.log2FoldChange) * m.tom_sig
    n = len(m)
    # Test 1: Arabidopsis consensus DEGs enriched among tomato DEGs?
    a = ((m.ath_cons != 0) & m.tom_sig).sum(); b = ((m.ath_cons != 0) & ~m.tom_sig).sum()
    c = ((m.ath_cons == 0) & m.tom_sig).sum(); d = ((m.ath_cons == 0) & ~m.tom_sig).sum()
    OR, p = fisher_exact([[a, b], [c, d]])
    # Test 2: direction concordance among genes DE in both
    both = m[(m.ath_cons != 0) & m.tom_sig]
    conc = (np.sign(both.ath_lfc) == np.sign(both.log2FoldChange)).mean() if len(both) else np.nan
    # Test 3: genome-wide LFC correlation
    rho, prho = spearmanr(m.ath_lfc, m.log2FoldChange, nan_policy="omit")
    # Test 4: correlation restricted to Arabidopsis consensus genes
    mc = m[m.ath_cons != 0]
    rho_c, prho_c = spearmanr(mc.ath_lfc, mc.log2FoldChange, nan_policy="omit")
    print(f"\n=== Tomato {tissue} ===")
    print(f"one2one orthologs with data in both species: {n}")
    print(f"Arabidopsis consensus DEGs with tomato ortholog: {(m.ath_cons!=0).sum()}; of these DE in tomato: {a} ({a/(a+b):.1%}) vs background {c/(c+d):.1%}  Fisher OR={OR:.2f} p={p:.2e}")
    print(f"Direction concordance among shared DEGs: {conc:.1%} (n={len(both)})")
    print(f"Spearman rho all orthologs: {rho:.3f} (p={prho:.1e}); consensus genes only: {rho_c:.3f} (p={prho_c:.1e})")
    both = both.assign(ath_symbol=ath.loc[both["at"], "SYMBOL"].values).sort_values("ath_lfc")
    both.to_csv(OUT + f"shared_DEGs_{tissue}.csv", index=False)
    res[tissue] = dict(n=n, cons=(m.ath_cons != 0).sum(), a=a, b=b, c=c, d=d, OR=OR, p=p, conc=conc, nboth=len(both), rho=rho, rho_c=rho_c)
    print("Top concordant down:", both[(np.sign(both.ath_lfc) == np.sign(both.log2FoldChange))].head(12)[["sl", "at", "ath_symbol", "ath_lfc", "log2FoldChange"]].to_string(index=False))
    print("Top concordant up:", both[(np.sign(both.ath_lfc) == np.sign(both.log2FoldChange))].tail(12)[["sl", "at", "ath_symbol", "ath_lfc", "log2FoldChange"]].to_string(index=False))
pd.DataFrame(res).T.to_csv(OUT + "pilot_summary.csv")
