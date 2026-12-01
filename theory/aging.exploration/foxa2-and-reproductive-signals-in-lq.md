# FOXA2 and reproductive signals in primate LQ

The FOXA2 pathway is enriched in the saved primate longevity quotient (LQ) gene set. Six CAAS genes support the annotation. All six also appear in the later LQ run with paired Ornstein–Uhlenbeck (OU) correction. Among them, **ABCC4 provides the clearest experimental link to embryo implantation**. Its transcript is reduced after uterine *Foxa2* deletion in a mouse model that retains uterine glands, and an independent uterine *Abcc4* knockdown experiment impaired implantation.

## What the LQ enrichment shows

The enrichment run started from 4 vs 4 discovery with patterns 1–3 and applied positional BH at 10%. Dense clusters were identified before retaining sites with 5 vs 5 support and patterns 1 or 2. After cluster removal, the query contained 841 genes. g:Profiler used the LQ-specific background of 10,916 testable genes with g:SCS correction. For the two terms below, the effective annotated background was 10,802 genes and the effective query size was 828. Expected counts are term size × effective query size / effective background. [Saved significant terms](analyses/fq-lq-pool4-bh10/lq/gprofiler/enrichment_significant_results.tsv) · [Term–gene evidence](analyses/fq-lq-pool4-bh10/lq/gprofiler/enrichment_significant_term_genes.tsv)

| Term | ID | Observed | Expected | Fold | g:SCS-adjusted p |
|---|---|---:|---:|---:|---:|
| FOXA2 pathway | WP:WP5066 | 6 | 0.843 | 7.12 | 0.01646 |
| Male infertility | HP:0003251 | 23 | 8.51 | 2.70 | 0.01678 |

The six contributing genes are **ABCC2, ABCC3, ABCC4, IRS1, MLXIPL and PPARGC1B**. FOXA2 itself is absent from that intersection. WP5066 describes a broader regulatory network with metabolic and transporter components. The reproductive interpretation specifically concerns evidence connecting members of that network to the uterus. [WikiPathways gene set in MSigDB](https://gsea-msigdb.org/gsea/msigdb/Human/geneset/WP_FOXA2_PATHWAY.html)

In the broader LQ 4 vs 4 list without the final 5 vs 5 support requirement, *Male infertility* and *Decreased fertility in males* passed g:SCS at 5% with adjusted p-values of 0.0000621 and 0.000489. The HPO terms *Female infertility* and *Decreased fertility in females* each had adjusted p = 1. The uterine evidence discussed below concerns the FOXA2 pathway, a separate annotation. [Broader LQ significant terms](analyses/fq-lq-pool4-patterns12-bh10/lq/gprofiler/enrichment_significant_results.tsv)

## Functions of the six genes

| Gene | Function relevant to WP5066 |
|---|---|
| ABCC2 (MRP2) | Canalicular efflux transporter for conjugated bilirubin and other organic anions, including some conjugated steroid metabolites. |
| ABCC3 (MRP3) | Basolateral efflux transporter that moves conjugated metabolites from hepatocytes toward the circulation. |
| ABCC4 (MRP4) | Efflux transporter for prostaglandins and cyclic nucleotides. In endometrial cells, MRP4 also stabilizes β-catenin through protein interaction. |
| IRS1 | Insulin receptor substrate that relays insulin and IGF signals to pathways including PI3K–AKT. |
| MLXIPL (ChREBP) | Glucose-responsive transcription factor that regulates glycolytic and lipogenic gene expression. |
| PPARGC1B (PGC-1β) | Transcriptional coactivator involved in mitochondrial and lipid metabolism. |

Mouse liver experiments detected FOXA2 occupancy at a regulatory site in *Abcc2* and changes in transporter expression after hepatocyte deletion of *Foxa2*. These results connect the ABCC genes to the hepatic FOXA2 network. The direct evidence for *Abcc2* in hepatocytes concerns that tissue. [Hepatic FOXA2 and bile acid homeostasis](https://pmc.ncbi.nlm.nih.gov/articles/PMC4095974/) · [Hepatic FOXA2 networks](https://pmc.ncbi.nlm.nih.gov/articles/PMC2712224/) · [IRS signaling](https://www.jci.org/articles/view/120843) · [ChREBP](https://www.nature.com/articles/nature10986) · [PGC-1β](https://pubmed.ncbi.nlm.nih.gov/17141629/)

## What changes after uterine Foxa2 deletion

I checked the six mouse gene symbols against the published differential-expression tables for gestational day 4 (GD4). The authors compared controls with two uterine *Foxa2* deletion models. The *Ltf*-Cre model retains uterine glands. The *Pgr*-Cre model lacks glands, so its whole-uterus expression differences can include effects of altered tissue composition. The log₂ fold changes below are mutant relative to control. FDR values are those reported by the authors. [Mouse uterine transcriptome study](https://www.nature.com/articles/s41467-018-04848-8) · [Supplementary Data 1, glandless model](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-018-04848-8/MediaObjects/41467_2018_4848_MOESM4_ESM.xlsx) · [Supplementary Data 2, gland-containing model](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-018-04848-8/MediaObjects/41467_2018_4848_MOESM5_ESM.xlsx)

| Gene | Model with a reported change at GD4 | Control and mutant FPKM | log₂ fold change | FDR |
|---|---|---:|---:|---:|
| Abcc4 | Ltf-Cre, glands retained | 13.19 to 10.13 | −0.3804 | 0.0008045 |
| Irs1 | Pgr-Cre, glandless | 3.94 to 6.12 | +0.6810 | 1.09 × 10⁻⁸ |
| Mlxipl | Pgr-Cre, glandless | 0.240 to 0.432 | +0.8628 | 0.005711 |

*Abcc2*, *Abcc3* and *Ppargc1b* did not appear among the reported GD4 hits in these two tables. *Abcc3* and *Ppargc1b* changed between GD4 and GD6 in control uteri, which is evidence of stage-dependent expression. *Abcc4* and *Irs1* also changed between the two stages in controls. [Supplementary Data 7, control time course](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-018-04848-8/MediaObjects/41467_2018_4848_MOESM10_ESM.xlsx)

Three findings support the uterine interpretation:

- **FOXA2 and uterine receptivity.** Mouse experiments show that FOXA2 is required for normal glandular differentiation and LIF production around implantation. [FOXA2-dependent glandular differentiation](https://www.nature.com/articles/s41467-025-57848-w)
- **ABCC4 and implantation.** Uterine MRP4 knockdown in mice reduced β-catenin, downregulated Wnt target genes and impaired implantation. Blocking β-catenin degradation rescued implantation. The study also reported ABCC4 and β-catenin colocalization and co-immunoprecipitation in human and mouse endometrium, and an association with Wnt signaling in receptive human endometrium. [ABCC4 functional study](https://pubmed.ncbi.nlm.nih.gov/31410201/)
- **IRS1 and MLXIPL.** Their expression changes after *Foxa2* deletion in the glandless model make them candidates for further study. Human stromal cell experiments provide supporting context for insulin signaling during decidualization. In the functional knockdown study, the demonstrated requirement was for IRS2. [Human endometrial stromal-cell expression study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5414786/) · [IRS2 functional study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6986554/)

The chain supported by the two mouse studies is **uterine FOXA2 loss → lower Abcc4 RNA** and **uterine Abcc4 knockdown → impaired implantation**. Direct FOXA2 binding at the *Abcc4* locus in the uterus and mediation of the FOXA2 implantation phenotype by ABCC4 remain open questions. The hepatic results and the uterine results distinguish the two tissue contexts.

## CAAS in the later paired OU LQ run

The later direct 5 vs 5 LQ run used patterns 1–2, paired OU scaling and BH at 5% over 4,189 observed divergent columns. It contains all six genes. The positions below are **zero-based multiple-alignment columns**. FG and BG letters record the residues reported by the discovery for the primary pattern. [LQ result table](runs/lq_divergence_paired_ou/lq_divergence_paired_ou_fdr05.tsv)

| Gene | Alignment column | Pattern | FG vs BG | Adjusted OU-scaled score |
|---|---:|---:|---|---:|
| ABCC2 | 247 | 2 | R vs K/S/T | 0.01436 |
| ABCC2 | 334 | 1 | N vs S | 0.01405 |
| ABCC3 | 501 | 1 | G vs W | 0.01405 |
| ABCC3 | 544 | 2 | T vs A/D | 0.01405 |
| ABCC4 | 1039 | 1 | Q vs R | 0.01405 |
| IRS1 | 1232 | 2 | R vs H/L | 0.01405 |
| MLXIPL | 209 | 2 | R vs E/G/K | 0.01453 |
| PPARGC1B | 399 | 2 | R vs C/H | 0.01405 |

Among these six, **ABCC4 and PPARGC1B** are also present in the mapped Farré list, and **PPARGC1B** is present in the FQ list. Those are gene-level overlaps. The function and orthologous protein coordinate of the primate ABCC4 Q/R site have yet to be established. [Saved LQ, FQ and Farré gene lists](analyses/fq-lq-farre-venn/)

**Interpretation.** The LQ result supports enrichment of a FOXA2-related network and nominates ABCC4 as a candidate linking that network to a reproductive phenotype. The *Male infertility* HPO term supports a separate male reproductive signal in the same enrichment run. The two observations motivate a reproductive hypothesis for LQ while leaving the effects of the individual primate substitutions unresolved.
