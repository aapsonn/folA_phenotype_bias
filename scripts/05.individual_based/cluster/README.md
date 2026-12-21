# Cluster job files (documentation)

These files are specific to the cluster the simulations ran on (Slurm, `conda-shell`, environment `simupop`)
and will not run unchanged elsewhere. They record the exact parameters of each condition.

- `run_simulations_n<N>_m<mu>.slurm` — one Slurm array per condition; each task runs one population:
  `python run_simulation_de.py --pop_size <N> --n_gen 20000 --mut_rate <mu> --frequ_recording <f> --output_dir n<N>m<mu> --starting_genotype <genotype>`
  with f = 1 for N = 100 and 1,000 and f = 5 for N = 10,000, and the start genotype taken from line `$SLURM_ARRAY_TASK_ID` of
  `1100_random_starts_nuc_seed123.csv` (`--array=1-1100`, as in the files). The remaining 400 populations per condition
  were run with the same files, changed to `400_random_starts_nuc_seed123.csv` and `--array=1-400` (1,500 populations in total).
- `../calculate_10_fix_freq.r` — summarises each condition into `<condition>_time.rds`.
- `make_last_gen_all.sh` — last recorded generation of every population → `last_gen_all.csv` (Fig. S12).
- `compress_all.sh` — packs the raw output into `raw_simulations/<condition>.tar.xz` (Zenodo).

Nine conditions: N = 100, 1,000, 10,000 and Nµ = 0.01, 0.1, 1.
