#!/bin/bash
#SBATCH --job-name=process_line
#SBATCH --output=result_%A_%a.out  # %A is replaced by job ID and %a by the array index
#SBATCH --error=result_%A_%a.err
#SBATCH --time=01:00:00  # Example time, adjust as necessary
#SBATCH --mem=1G  # Example memory, adjust as necessary
#SBATCH --array=1-1100  # Creates 400 separate jobs
#SBATCH --cpus-per-task=1  # Adjust based on your needs
##SBATCH --qos=normal
##SBATCH --partition=default-standard

#mkdir -p  n10000m1e-62


conda-shell -c "genotype=\$(sed -n \"${SLURM_ARRAY_TASK_ID}p\" 1100_random_starts_nuc_seed123.csv); conda activate simupop &&  python -m run_simulation_de --pop_size 1000 --n_gen 20000 --mut_rate  1e-4 --frequ_recording 1 --output_dir n1000m1e-4 --starting_genotype \${genotype}"
