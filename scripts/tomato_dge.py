"""Tomato (OSD-767) flight vs ground DGE, per tissue, with light regimen as covariate."""
import pandas as pd, numpy as np, sys
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

RAW = "raw/"
counts = pd.read_csv(RAW + "GLDS-709_rna_seq_STAR_Unnormalized_Counts_GLbulkRNAseq.csv", index_col=0)
rs = pd.read_csv(RAW + "GLDS-709_rna_seq_bulkRNASeq_v2_runsheet.csv").set_index("Sample Name")
meta = pd.DataFrame({
    "flight": rs["Factor Value[Spaceflight]"].map({"Space Flight": "FLT", "Ground Control": "GC"}),
    "light": rs["Factor Value[light regimen]"].str.replace("-rich", ""),
    "tissue": ["Root" if "Root" in s else "Leaf" for s in rs.index],
})
counts = counts[meta.index]
print(meta.groupby(["tissue", "flight", "light"]).size())

out = {}
for tissue in ["Leaf", "Root"]:
    m = meta[meta.tissue == tissue]
    c = counts[m.index].T
    c = c.loc[:, (c > 0).sum() >= 3]
    c = c.loc[:, c.sum() >= 10]
    dds = DeseqDataSet(counts=c.astype(int), metadata=m, design="~ light + flight", quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["flight", "FLT", "GC"], quiet=True)
    st.summary()
    r = st.results_df
    r.to_csv(f"out/tomato_{tissue}_FLTvGC.csv")
    sig = r[(r.padj < 0.05)]
    print(tissue, "tested", len(r), "padj<0.05:", len(sig), "up", (sig.log2FoldChange > 0).sum(), "down", (sig.log2FoldChange < 0).sum())
