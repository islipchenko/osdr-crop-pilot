# Does the Arabidopsis spaceflight response predict crop responses? Pilot analysis

Pilot analysis supporting a Space Crops track proposal to NASA's Data to Discovery Challenge (DrivenData competition 314). Team BluHatch Research: Alexandra Lauren Confair (lead), Illia Slipchenko. Analysis designed and directed by Illia Slipchenko.

It tests whether the Arabidopsis spaceflight transcriptome signature predicts the flight response of tomato grown on the ISS, using only public OSDR data and GeneLab-processed tables.

## Result in one line

The Arabidopsis flight signature has no predictive value for tomato leaf. In tomato root it identifies the responding genes, but 89% of them change in the opposite direction, and this holds across three independent Arabidopsis flight experiments and survives changes of quantifier, DE method, and expression stratum. The heat-shock module (HSFA2, HSP70, HSP101) is the clearest reversed component.

## Data

All inputs are downloaded from OSDR at run time. Nothing in this repository redistributes OSDR data.

| Dataset | Used for | Files |
|---|---|---|
| OSD-767 (GLDS-709) | Tomato, ISS Veggie, leaf and root | STAR and RSEM unnormalized counts, runsheet |
| OSD-37 (GLDS-37) | Arabidopsis, 4 ecotypes, APH | GeneLab differential expression table |
| OSD-427 (GLDS-427) | Arabidopsis, WT and methylation mutants, root and leaf | GeneLab differential expression table |
| OSD-217 (GLDS-217) | Arabidopsis, root and leaf, TAGES | GeneLab differential expression table |
| Ensembl Plants BioMart | Tomato to Arabidopsis orthologs | `tomato_ath_orthologs.tsv` (included; release of May 2026) |

Download the OSDR files from each dataset's page at https://osdr.nasa.gov and place them in `raw/`. Exact file names are in the scripts.

## Scripts

Run in this order. Each script writes to `out/`.

| Script | What it does |
|---|---|
| `tomato_dge.py` | DESeq2 (pydeseq2) on OSD-767 STAR counts, flight vs ground, per organ, light regimen as covariate. Writes `tomato_Leaf_FLTvGC.csv`, `tomato_Root_FLTvGC.csv`. |
| `cross_species.py` | Builds the Arabidopsis consensus signature from OSD-37 (padj < 0.05, same sign in at least 3 of 4 ecotypes), maps through one-to-one orthologs, tests enrichment, direction concordance, and rank correlation against tomato. Writes `shared_DEGs_*.csv`, `pilot_summary.csv`. |
| `organ_matched.py` | Repeats the test with organ-resolved Arabidopsis root and leaf contrasts from OSD-427 (wild type) and OSD-217. Writes `organ_matched_summary.csv`, `organmatched_shared_*.csv`. |
| `aim3_artefact_check.py` | Robustness: RSEM vs STAR counts, DESeq2 vs OLS on log-CPM, baseline-expression quartiles, and direction sanity on known flight-induced genes. |

## Environment

Python 3.11 or later with `pandas`, `numpy`, `scipy`, `statsmodels`, `matplotlib`, and `pydeseq2` (0.7.0 was used). Install with

```
pip install pandas numpy scipy statsmodels matplotlib pydeseq2
```

Total run time is a few minutes on a laptop. The OSD-37 and OSD-427 differential expression tables are 150 MB and 270 MB respectively.

## Output tables

- `tomato_Leaf_FLTvGC.csv`, `tomato_Root_FLTvGC.csv`: DESeq2 results, tomato flight vs ground
- `shared_DEGs_Leaf.csv`, `shared_DEGs_Root.csv`: genes significant in both species with fold changes and Arabidopsis symbols
- `pilot_summary.csv`, `organ_matched_summary.csv`: the statistics reported in the proposal
- `pilot_arabidopsis_vs_tomato.png`: Figure 1 of the proposal

## AI use

Illia Slipchenko designed the analysis, chose the datasets and robustness checks, and reviewed each result. Claude (Anthropic, Claude Fable 5.1) was used on 16 December 2026 as a coding and drafting assistant to implement the scripts to his specification and to draft this README. The authors reviewed the code and text and are responsible for them. This is disclosed in the proposal's AI use statement.

## License

MIT, as required by the competition rules for publicly shared code. OSDR data are subject to the OSDR terms and conditions and should be cited per OSDR's citation guidelines.
