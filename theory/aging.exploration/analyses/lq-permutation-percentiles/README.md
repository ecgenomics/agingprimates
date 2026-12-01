# LQ p-value percentiles under label permutation

The replay uses the 11,224 alignments containing all observed contrast species, pooled support 5 vs 5, patterns 1–2, a maximum whole-column gap fraction of 0.5, and at least five ungapped species in each assigned pool. It samples 1,000 distinct uniform assignments of seven FG and six BG labels, excluding the observed assignment, with seed 260811. The nominal score uses the unchanged whole-column composition. A rank cutoff at fraction f is the observed score at rank ceil(f times the number of discoveries) in that replicate.

The four cutoff histograms use one cutoff per permutation. The cumulative plot uses one empirical distribution per permutation and shows the pointwise median and 5th–95th percentile band. The observed contrast is shown separately. The uniform label null is a sensitivity analysis and assumes species labels are exchangeable. These percentiles characterize the lower tail of the scores conditional on a discovery appearing in the given assignment.

The raw LQ control matches the 1,000 indexed discovery coordinates and their nominal scores exactly. The replay and plots were generated outside the CAAStools pipeline.

From the project root, build the standalone matcher with `rustc -O --edition 2021 --crate-type cdylib theory/aging.exploration/analyses/lq-permutation-percentiles/bootstrap.rs -o theory/aging.exploration/analyses/lq-permutation-percentiles/bootstrap.so`. Then run `OPENBLAS_NUM_THREADS=1 python theory/aging.exploration/analyses/lq-permutation-percentiles/replay_percentiles.py "$PWD"`. The replay reads the original packed input from `/tmp/aging_lq_20261128_all13/packs`.
