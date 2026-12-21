#!/usr/bin/env bash
# Author: Andrei Papkou (aapsonn@gmail.com)
# Re-create out_data/, figures/ and stats/ from in_data/ and the precomputed adaptive walks
# (adaptive_walks/) and simulation summaries (individual_based/summaries/) (Zenodo). Run from the repository root in the
# analysis environment (envs/analysis.yaml). Takes about 5 minutes.
# The adaptive walks (scripts/02.adaptive_walks/02.run_walks.sh) and the individual-based
# simulations (scripts/05.individual_based/run_simulation_de.py) were run on a cluster and are not re-run here.
set -e
mkdir -p figures stats

Rscript scripts/01.landscape/01.make_landscape.R
Rscript scripts/01.landscape/02.aa_landscapes.R
Rscript scripts/01.landscape/03.simulation_graphs.R
Rscript scripts/02.adaptive_walks/01.define_start_genotypes.R

for s in scripts/03.figures/*.R scripts/04.statistics/*.R; do
    name=$(basename "$s" .R)
    echo "$name"
    out=$(Rscript "$s")
    # keep a stats file only if the script printed something
    if [ -n "$out" ]; then printf '%s\n' "$out" > "stats/$name.txt"; fi
done
