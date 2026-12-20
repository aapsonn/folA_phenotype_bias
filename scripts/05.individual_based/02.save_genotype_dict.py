# Author: Andrei Papkou (aapsonn@gmail.com)
# Individual-based simulations, step 2: genotype index table and the genotype -> index / fitness
# dictionaries read by run_simulation_de.py. Code from 06.individual_based_simul_de/01.save_genotype_dict.ipynb.
# Run from the repository root:  python scripts/05.individual_based/02.save_genotype_dict.py
import os
import numpy as np
import pandas as pd

D = "out_data/06.individual_based_simul_de"

df = pd.read_csv(os.path.join(D, "fitness_all_decoded_de.csv"))

df['genotype_ind'] = np.arange(1,len(df)+1).astype(int)

# select columns aa, sv, and genotype_ind

df[[ 'aa', 'SV', 'genotype_ind' ]].to_csv(os.path.join(D, "genotype_ind_to_sv.csv"), index=False)

genotype_dict= dict()
for index,row in df.iterrows():
    
    genot = (row['p01'], row['p02'], row['p03'],
             row['p04'], row['p05'], row['p06'],
             row['p07'], row['p08'], row['p09'])
    genotype_dict[genot] = row['genotype_ind']

np.save(os.path.join(D, 'genotype_dictionary_de.npy'), genotype_dict)

fitness_dict= dict()
for index,row in df.iterrows():
    
    genot = (row['p01'], row['p02'], row['p03'],
             row['p04'], row['p05'], row['p06'],
             row['p07'], row['p08'], row['p09'])
    fitness_dict[genot] = row['fitness']


np.save(os.path.join(D, 'fitness_dictionary_de.npy'), fitness_dict)
