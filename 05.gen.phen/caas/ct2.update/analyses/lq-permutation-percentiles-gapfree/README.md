# Gap-free LQ nominal p-value percentiles

The replay uses the 11,224 PGA alignments containing the 13 LQ contrast
species. Every eligible column has no gap in any of those 13 species.
The whole-column gap cap is 0.5 and pooled support is 5 vs 5 in patterns
1–2. The nominal hypergeometric score uses all non-gap residues in the
alignment column and fixed support sizes. Each of the same 1,000 distinct
uniform label permutations assigns seven FG and six BG species.

For each fraction f, the within-replicate cutoff is the p-value at rank
ceil(f times the number of discoveries). The cutoff summary reports the
median cutoff across permutations and the central 90% range. Each gene
list contains the observed genes with a site at or below the corresponding
median cutoff. The cutoff fractions describe within-replicate ranks.

- [Nominal p-value distribution](nominal-pvalue-distribution.pdf)
- [Distributions of the four cutoffs](cutoff-distributions.pdf)
- [Cutoff summary](cutoff-summary.txt)
- [One row per permutation](within-replicate-percentiles.txt)

The standalone replay verifies the observed columns
and scores against the gap-free subset of the earlier indexed LQ discovery.
To reproduce from the project root, first compile `bootstrap.rs` to
`bootstrap.so` in this directory using `rustc -O --edition 2021 --crate-type cdylib`.
Then invoke the script with the project root as its sole argument. It reads
the existing all-13 packs in `/tmp/aging_lq_20261128_all13/packs`.
