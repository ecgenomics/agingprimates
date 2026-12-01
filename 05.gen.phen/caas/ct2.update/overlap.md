# Aging CAAS overlap tests

All p-values below are one-sided Fisher exact tests for enrichment. The input lists are the final LQ and FQ discoveries after nominal BH at 10%, strict pooled 5 vs 5 support in patterns 1–2, and dense-cluster removal.

## LQ and FQ

| Unit and background | Universe | LQ in universe | FQ in universe | Shared | Expected | Odds ratio | P |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Genes analyzed in both runs | 11,058 | 825 | 915 | 155 | 68.27 | 2.884 | 6.617e-24 |
| Genes with a testable position in both runs | 10,153 | 822 | 914 | 155 | 74.00 | 2.624 | 2.008e-20 |
| Identical alignment columns testable in both runs | 164,136 | 618 | 338 | 12 | 1.273 | 9.913 | 9.155e-09 |

The gene table for the shared analyzed background is `[[155, 670], [760, 9473]]`. The positional table is `[[12, 606], [326, 163192]]`. Rows indicate LQ membership and columns indicate FQ membership, with positive membership first. Of the 968 final LQ sites, 189 lie in the 1,112 final FQ genes.

## LQ and Farré et al. 2021

The external gene sets use the [Aging RefSeq mapping](reference/farre2021/farre2021_refseq_to_gene.tsv) and the complete 6 vs 6 Farré discovery criteria. The common background is the intersection of the LQ analyzed genes and the [PGA reference background](reference/farre2021/background_genes.txt).

| Background | Farré patterns | Universe | LQ | Farré | Shared | Expected | Odds ratio | P |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Common | All | 11,219 | 841 | 1,487 | 195 | 111.47 | 2.123 | 1.886e-16 |
| Common | 1–2 | 11,219 | 841 | 1,279 | 173 | 95.88 | 2.171 | 8.330e-16 |
| Common | 3 | 11,219 | 841 | 312 | 46 | 23.39 | 2.200 | 6.732e-06 |
| Full PGA | All | 16,133 | 841 | 2,073 | 195 | 108.06 | 2.156 | 1.829e-17 |
