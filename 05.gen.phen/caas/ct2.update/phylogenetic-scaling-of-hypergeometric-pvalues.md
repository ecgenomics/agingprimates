# Phylogenetic scaling of hypergeometric p-values

## Procedure

1. Fix the observed contrast, the alignment columns, the discovery rules and the positional BH universe. The LQ example uses patterns 1 and 2, minimum support of five species per side, observed groups of seven foreground (FG) and six background (BG) species, and 172,752 eligible columns.
2. Generate two panels of 10,000 replicates each. The phylogenetic panel uses Brownian motion on the LQ tree and assigns the observed phenotype ranks to the simulated ranks before reconstructing the groups. The uniform panel draws 13 distinct species per replicate from the same 126 species with phenotype values and assigns the first seven to FG and the remaining six to BG. The runs used seed 260811.
3. Hold each alignment column fixed and replay the same event in both panels. A replicate counts as a hit if the sampled groups support pattern 1 or 2 with at least five non-gap supporting species on each side. Replicates failing coverage contribute zero hits and remain in the denominator.
4. Let H_BM and H_uniform be the per-column hit counts. Estimate the multiplier as (H_BM + 1) / (H_uniform + 1), using a pseudocount of one in each panel. Compute p_scaled = min(1, p_hyp × multiplier), where p_hyp is the CAAStools 5 vs 5 nominal probability calculated from residue counts in the complete alignment column, excluding gaps. Keep both hit counts to identify unstable ratios.
5. For the full-universe analysis, score every eligible column and rank the scaled values in ascending order. Report the scaled p-value at each requested rank percentile separately from its BH-adjusted value, and count positions and observed CAAS passing each BH threshold. Use zero-based alignment coordinates and the original positional universe.

## Interpretation

The ratio compares the frequency of the same pooled event under two simulated nulls. The analytic baseline uses fixed random groups of five versus five, while the pooled replay searches for support of five versus five inside groups of seven versus six. The scaled score and its BH-adjusted value are exploratory pending calibration. A percentile of the ranked scores does not estimate FDR. Increasing the number of replicates reduces Monte Carlo error in the multiplier.

## LQ checks and files

Across the 1,000 observed CAAS, the median Brownian motion multiplier was 10.99 at 10,000 replicates, 11.26 at 100,000, and 11.23 at one million. The median scaled p-value was 0.01312, 0.01352, and 0.01351, respectively. The smallest uniform hit count increased from 1 to 12 to 167. The minimum exploratory BH value was 1.00 in all three runs. Use 10,000 replicates per panel for the next exploratory pass and retain the hit counts for rare sites.

- Observed-site scoring script
- [Brownian motion panel and observed-site results at 10,000 replicas](analyses/lq-phylogenetic-ratio-bm/)
- [Observed-site results at 100,000 replicas](analyses/lq-phylogenetic-ratio-bm-100k/)
- [Observed-site results at one million replicas](analyses/lq-phylogenetic-ratio-bm-1m/)

The standalone full-universe script uses the eligibility masks archived in the original run and reads the alignment packs from the archived run's input set. Run it from the project root with:

```bash
python theory/aging.exploration/analyses/lq-phylogenetic-ratio-bm-universe/score_universe.py
```

The script currently reads packs from `/tmp/aging_lq_20261128_all13/packs`. If that temporary directory is gone, restore the input packs from the original run or point the script to packs containing the same alignments. It checks the 172,752-column count and verifies the scores of the 1,000 observed CAAS against the completed 10,000-replicate analysis before writing `ranking.tsv` and `summary.json`. The interrupted full-universe run left no verified ranking or threshold results.
