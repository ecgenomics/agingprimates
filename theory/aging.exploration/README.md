# Aging CAAS results

The latest LQ and FQ comparison uses direct pooled 5 vs 5 discovery, patterns 1 and 2, the observed-divergence positional universe, and paired OU scaling with 10,000 replicates. The BH values apply to the scaled hypergeometric score and are exploratory.

| Trait | Selected alignments | Divergent columns | CAAS at BH 5% | Genes at BH 5% |
| --- | ---: | ---: | ---: | ---: |
| LQ | 14,355 | 4,189 | 1,114 | 968 |
| FQ | 10,825 | 4,231 | 1,472 | 1,134 |

- [LQ paired OU run](runs/lq_divergence_paired_ou/) and [FQ paired OU run](runs/fq_divergence_paired_ou/)
- [LQ divergence and conditional replay](analyses/lq-divergence-conditional/) and [FQ observed divergence](analyses/fq-divergence/)
- [LQ model sensitivity](analyses/lq-divergence-phylogenetic-ratio/) and [FQ model sensitivity](analyses/fq-divergence-phylogenetic-ratio/)
- [Venn diagram, gene lists, and enrichment](analyses/fq-lq-farre-venn/)
- [FOXA2 and reproductive signals](foxa2-and-reproductive-signals-in-lq.md) · [ODT version](foxa2-and-reproductive-signals-in-lq.odt)
- [Phylogenetic scaling notes](phylogenetic-scaling-of-hypergeometric-pvalues.md)

The LQ and FQ gene sets share 176 genes. On the common background of 10,259 selected alignments the expected overlap is 76.35 genes (2.31-fold, one-sided Fisher p = 1.64 × 10⁻²⁸). The triple intersection with Farré contains 51 genes. The enrichment tables in the Venn directory distinguish the full PGA background from the shared alignment background.

The GitHub collection contains result tables, summaries, figures and notes. Large intermediate tables, resampling panels, raw API responses, prototype scripts and Nextflow archives are retained in the complete local project archive.

## Earlier 4 vs 4 comparison

This earlier comparison used indexed CAAStools discovery with pooled support 4 vs 4 and patterns 1–3 for both longevity quotient (LQ) and fertility quotient (FQ). Positional BH is applied to the nominal hypergeometric p-values at 10%. Dense clusters are then detected among all BH-passing sites, before retaining compatible pattern 1–2 events with at least five supporting FG species and five supporting BG species. A dense cluster contains at least three sites and occupies at least 70% of its inclusive alignment span.

## Main analysis

| Trait | Alignments analyzed | BH-testable positions | Sites after BH | Strict sites before removing clusters | Final sites | Final genes | g:Profiler background genes | Significant terms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| LQ | 11,224 | 527,999 | 59,876 | 1,000 | 968 | 841 | 10,916 | 4 |
| FQ | 14,715 | 269,320 | 27,001 | 1,467 | 1,341 | 1,112 | 13,552 | 19 |

LQ used the packs prefiltered to alignments containing every observed contrast species (7 FG and 6 BG). FQ used the original PGA packs and the observed contrast of 5 FG and 7 BG. Each run used its saved 10,000-replicate OU panel for per-position empirical replay. Empirical BH produced zero sites at 10% for both traits.

The [final LQ sites](analyses/fq-lq-pool4-bh10/lq/strict-bh10-no-dense-clusters.tsv) and [final FQ sites](analyses/fq-lq-pool4-bh10/fq/strict-bh10-no-dense-clusters.tsv) are accompanied by FDR settings, universe counts, and provenance in the [LQ run](runs/aging_lq_all13_pool4_patterns123_indexed/) and [FQ run](runs/aging_fq_pool4_patterns123_indexed/). Postfilter code reads the original runs from the project root.

## Functional enrichment

Each set used g:Profiler with a custom background consisting of genes with at least one testable position in that run. The organism is human, the query is unordered, and significance is g:SCS below 0.05. Both runs used annotation release `e114_eg62_p19_9dc92ac8`.

LQ yielded *Autosomal recessive inheritance*, *FOXA2 pathway*, *Male infertility*, and *ECM-receptor interaction*. FQ yielded 19 terms, including *Autosomal recessive inheritance*, *Complement and coagulation cascades*, *Complement system*, and *Blood clotting cascade*. The only shared significant term was *Autosomal recessive inheritance* (HP:0000007).

- [LQ enrichment and evidence](analyses/fq-lq-pool4-bh10/lq/gprofiler/)
- [FQ enrichment and evidence](analyses/fq-lq-pool4-bh10/fq/gprofiler/)
- [Earlier FQ run compared with the Aging archive](analyses/fq-bh10-gprofiler/)
- [Earlier LQ run compared with the Aging archive](analyses/lq-bh10-gprofiler/)

## Overlap and shared positions

The [Fisher comparisons](overlap.md) give the counts, background, odds ratios and one-sided exact p-values for LQ versus FQ and LQ versus Farré et al. (2021). The [twelve shared alignment columns](shared-sites.md) are annotated with their LQ and FQ patterns and the known functions of the corresponding human genes.

## P-value correction

The earlier baseline was one hypothesis per BH-testable alignment column, with the total testable position count as the denominator. Nominal hypergeometric and empirical replay p-values are adjusted separately. The nominal score uses the counts in the whole alignment column and the discovery support sizes, 4 vs 4 in the main analysis. The empirical score counts OU replicates with a pooled hit at the candidate column, with `(hits + 1)/(replicates + 1)` used for BH. The subsequent 5 vs 5 and pattern filters operate on the selected sites.

The methodological working note and earlier full-universe replay experiments are retained as historical records. The unrestricted OU replay reached an estimated minimum FDR of 8.80%. The panel restricted to the same 13 species but reassigning them between pools gave empirical q-values of 1 throughout. Those runs used a separate exploratory calibration that was rolled back from CAAStools.

- [Historical replay plots](analyses/aging-lq-fdr-preview.html)
- [Unrestricted per-replicate counts](analyses/aging-lq-discoveries-per-permulation.tsv)
- [Restricted per-replicate counts](analyses/aging-lq-restricted-ou-per-replicate.txt)
