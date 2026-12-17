"""Organ-matched test: Arabidopsis root/leaf flight DEGs (OSD-427 WT, OSD-217) vs tomato root/leaf (OSD-767)."""
import pandas as pd, numpy as np
from scipy.stats import fisher_exact, spearmanr
RAW = "raw/"; OUT = "out/"

def load(file, contrasts):
    hdr = pd.read_csv(RAW + file, nrows=0).columns
    idcol = hdr[0]
    cols = [idcol] + [f"{k}_{c}" for c in contrasts.values() for k in ("Log2fc", "Adj.p.value")]
    missing = [c for c in cols if c not in hdr]
    assert not missing, missing
    d = pd.read_csv(RAW + file, usecols=cols).set_index(idcol)
    out = {}
    for organ, c in contrasts.items():
        out[organ] = pd.DataFrame({"lfc": d[f"Log2fc_{c}"], "padj": d[f"Adj.p.value_{c}"]})
    return out

ath_sets = {
    "OSD-427 WT": load("GLDS-427_rna_seq_differential_expression.csv",
                       {"Leaf": "(Wild Type & Space Flight & leaf)v(Wild Type & Ground control & leaf)",
                        "Root": "(Wild Type & Space Flight & root)v(Wild Type & Ground control & root)"}),
    "OSD-217":    load("GLDS-217_rna_seq_differential_expression.csv",
                       {"Leaf": "(leaf & Space Flight)v(leaf & Ground Control)",
                        "Root": "(root & Space Flight)v(root & Ground Control)"}),
}
orth = pd.read_csv(RAW + "tomato_ath_orthologs.tsv", sep="\t"); orth.columns = ["sl", "at", "type", "pid", "conf"]
o11 = orth[orth.type == "ortholog_one2one"]

rows = []
for name, sets in ath_sets.items():
    for organ in ["Leaf", "Root"]:
        a = sets[organ]; a = a[a.lfc.notna()]
        tom = pd.read_csv(OUT + f"tomato_{organ}_FLTvGC.csv", index_col=0)
        m = o11.merge(tom[["log2FoldChange", "padj"]], left_on="sl", right_index=True).merge(a, left_on="at", right_index=True)
        m["asig"] = m.padj_y < 0.05 if "padj_y" in m else m["padj"] < 0.05
        m = m.rename(columns={"padj_x": "tpadj", "padj_y": "apadj"}) if "padj_x" in m else m
        m["tsig"] = m.tpadj < 0.05; m["asig"] = m.apadj < 0.05
        A = (m.asig & m.tsig).sum(); B = (m.asig & ~m.tsig).sum(); C = (~m.asig & m.tsig).sum(); D = (~m.asig & ~m.tsig).sum()
        OR, p = fisher_exact([[A, B], [C, D]])
        both = m[m.asig & m.tsig]
        conc = (np.sign(both.lfc) == np.sign(both.log2FoldChange)).mean()
        rho_all = spearmanr(m.lfc, m.log2FoldChange)[0]
        rho_a = spearmanr(m[m.asig].lfc, m[m.asig].log2FoldChange)[0]
        strong = both[(both.lfc.abs() > 1) & (both.log2FoldChange.abs() > 1)]
        conc_s = (np.sign(strong.lfc) == np.sign(strong.log2FoldChange)).mean() if len(strong) else np.nan
        rows.append(dict(ath=name, organ=organ, n_orth=len(m), ath_DEGs=int(m.asig.sum()), shared=int(A),
                         frac_in=A / (A + B), frac_bg=C / (C + D), OR=OR, p=p, concordance=conc, n_strong=len(strong),
                         concordance_strong=conc_s, rho_all=rho_all, rho_athDEG=rho_a))
        both.assign(concordant=np.sign(both.lfc) == np.sign(both.log2FoldChange)).to_csv(OUT + f"organmatched_shared_{name.split()[0]}_{organ}.csv", index=False)
res = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print(res.round(3).to_string(index=False))
res.to_csv(OUT + "organ_matched_summary.csv", index=False)

# Arabidopsis-vs-Arabidopsis sanity check: do 427 and 217 agree with each other, and with OSD-37?
ECO = ["Col-0", "Cvi-0", "Ler-0", "Ws-2"]
cols = ["TAIR"] + [f"Log2fc_(Space Flight & {e})v(Ground Control & {e})" for e in ECO]
s37 = pd.read_csv(RAW + "GLDS-37_rna_seq_differential_expression_GLbulkRNAseq.csv", usecols=cols).set_index("TAIR").mean(axis=1)
print("\nArabidopsis internal consistency (Spearman of log2FC, all genes):")
for organ in ["Leaf", "Root"]:
    a = ath_sets["OSD-427 WT"][organ].lfc; b = ath_sets["OSD-217"][organ].lfc
    j = pd.concat([a, b, s37], axis=1, join="inner").dropna(); j.columns = ["427", "217", "37"]
    print(f"  {organ}: 427 vs 217 rho={spearmanr(j['427'], j['217'])[0]:+.3f}; 427 vs 37(seedling) rho={spearmanr(j['427'], j['37'])[0]:+.3f}; 217 vs 37 rho={spearmanr(j['217'], j['37'])[0]:+.3f}  (n={len(j)})")
