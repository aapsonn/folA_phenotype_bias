#!/usr/bin/env bash
# Author: Andrei Papkou (aapsonn@gmail.com)
# Step 5. Adaptive walks used in the paper, as run on the cluster (commands from
# 11.low10_balanced/02.run_simulations.ipynb; there each line was wrapped in `sbatch --wrap`).
# --n = walks per thread, --t = threads; walks = n x t. --seed only sets the choice of start genotypes.
# The walk files used in the paper are in adaptive_walks/ (Zenodo).
# Run from adaptive_walks/ after steps 1-4 (simulation graphs and start genotypes in out_data/simulation_inputs/).
S=../scripts/02.adaptive_walks/run_kimura_sim_from_given_points.r
G=../out_data/simulation_inputs

# DHFR landscape: 80,000 walks + 20,000 more (seed 124) = 100,000 per population size
for N in 1e8 1e3 1e2 1e1; do
  Rscript $S --graph $G/graph_for_simul_nuc_N${N}.rds --out walks_nuc_N${N}_from_0.1lowest_balanced.rds --n 10000 --t 8 --start $G/start_nuc_0.1lowest_balanced.rds
  Rscript $S --graph $G/graph_for_simul_nuc_N${N}.rds --out walks_nuc_N${N}_from_0.1lowest_balanced_add20k.rds --n 1000 --t 20 --start $G/start_nuc_0.1lowest_balanced.rds --seed 124
done
Rscript -e '
for (N in c("1e8","1e3","1e2","1e1")) {
  a <- readRDS(sprintf("walks_nuc_N%s_from_0.1lowest_balanced.rds", N))
  b <- readRDS(sprintf("walks_nuc_N%s_from_0.1lowest_balanced_add20k.rds", N))
  stopifnot(length(a) == 80000, length(b) == 20000)
  saveRDS(c(a, b), sprintf("walks_nuc_N%s_from_0.1lowest_balanced_100k.rds", N))
}'

# equal-fitness landscape, 100,000 walks
Rscript $S --graph $G/graph_for_simul_nuc_N1e8_neutral.rds --out walks_nuc_N1e8_from_0.1lowest_neutral_balanced.rds --n 5000 --t 20 --start $G/start_nuc_0.1lowest_balanced.rds

# equal-abundance landscape, 100,000 walks
Rscript $S --graph $G/graph_for_simul_mean_any_N1e8.rds --out walks_mean_any_N1e8_from_0.1lowest_balanced.rds --n 10000 --t 10 --start $G/start_aa_0.1lowest_balanced.rds
